#include "mainwindow.h"
#include <QtWidgets>
#include <QtSvg/QSvgGenerator>
#include <QFile>
#include <QTextStream>
#include <QShortcut>
#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>

std::vector<TangentCircle> solveOne(const Circle& c1, const Circle& c2, const Circle& c3, const int signs[3])
{
    const int sign1 = signs[0];
    const int sign2 = signs[1];
    const int sign3 = signs[2];
    double K1 = c1.power(), K2 = c2.power(), K3 = c3.power();

    double A2 = 2*(c2.x-c1.x), B2 = 2*(c2.y-c1.y), C2 = 2.0*(sign2*c2.r - sign1*c1.r), D2 = K2-K1;
    double A3 = 2*(c3.x-c1.x), B3 = 2*(c3.y-c1.y), C3 = 2.0*(sign3*c3.r - sign1*c1.r), D3 = K3-K1;

    double M = A2*B3 - A3*B2;
    if (std::abs(M) < 1e-12)
        return {};

    double x0 = (D2*B3 - D3*B2) / M, xR = (C3*B2 - C2*B3) / M;
    double y0 = (A2*D3 - A3*D2) / M, yR = (A2*C3 - A3*C2) / M;

    double ax = x0 - c1.x, ay = y0 - c1.y;
    double alpha = xR*xR + yR*yR - 1.0;
    double beta  = 2.0*(ax*xR + ay*yR - sign1*c1.r);
    double gamma = ax*ax + ay*ay - c1.r*c1.r;

    std::vector<TangentCircle> out;
    auto add = [&](double R)
    {
        if (!std::isfinite(R) || !(R > 1e-9))
                return;
            const double x = x0 + xR * R;
            const double y = y0 + yR * R;
            if (!std::isfinite(x) || !std::isfinite(y))
                return;
            out.push_back({{x, y, R}, sign1, sign2, sign3});   //半径0的点解不当作圆
    };

    if (std::abs(alpha) < 1e-12)
    {
        if (std::abs(beta) > 1e-12) add(-gamma / beta);
    }
    else
    {
        double disc = beta*beta - 4*alpha*gamma;
        if (disc >= -1e-9)
        {
            if (disc < 0) disc = 0;
            double sq = std::sqrt(disc);
            add((-beta + sq) / (2*alpha));
            add((-beta - sq) / (2*alpha));
        }
    }
    return out;
}
std::vector<TangentCircle> solve_ttr(const Circle& c1, const Circle& c2,double targetRadius)
{
    std::vector<TangentCircle> results;
    if (targetRadius <= 1e-9) return results;   //半径0不算圆

    for (int s1 : {1, -1})
    {
        for (int s2 : {1, -1})
        {
            double r1 = (s1 == 1) ? (targetRadius + c1.r) : std::abs(targetRadius - c1.r);
            double r2 = (s2 == 1) ? (targetRadius + c2.r) : std::abs(targetRadius - c2.r);
            if (r1 <= 1e-9 || r2 <= 1e-9)
                continue;
            double dx = c2.x - c1.x, dy = c2.y - c1.y;
            double d  = std::sqrt(dx * dx + dy * dy);

            const double eps = 1e-9;
            if (d > r1 + r2 + eps) continue;// 两轨迹圆外离
            if (d < std::abs(r1 - r2) - eps) continue;// 一圆包含另一圆
            if (d < eps) continue;// 同心无解或无穷多解跳过

            double a  = (r1*r1 - r2*r2 + d*d) / (2.0*d);
            double h2 = r1*r1 - a*a;
            if (h2 < 0) h2 = 0;
            double h  = std::sqrt(h2);

            double xm = c1.x + a * dx / d;
            double ym = c1.y + a * dy / d;
            double rx = -dy * (h / d);
            double ry =  dx * (h / d);

            results.push_back({{xm + rx, ym + ry, targetRadius}, s1, s2, 0});
            if (h > eps)
                results.push_back({{xm - rx, ym - ry, targetRadius}, s1, s2, 0});
        }
    }
    return results;
}

std::vector<TangentCircle> solve_ttt(const Circle& c1, const Circle& c2,const Circle& c3)
{
    std::vector<TangentCircle> all;
    for (int s1 : {1, -1})
        for (int s2 : {1, -1})
            for (int s3 : {1, -1})
            {
                const int signs[3] = {s1, s2, s3};
                std::vector<TangentCircle> part = solveOne(c1, c2, c3, signs);
                for (const TangentCircle& sol : part)
                {
                    if (!std::isfinite(sol.c.x) || !std::isfinite(sol.c.y) || !std::isfinite(sol.c.r) || sol.c.r <= 1e-9)
                        continue;
                    if (tangent(sol.c, c1, s1) &&tangent(sol.c, c2, s2) &&tangent(sol.c, c3, s3))
                        all.push_back(sol);
                }
            }
    return all;
}

std::vector<TangentCircle> dedupSolutions(std::vector<TangentCircle> sols)
{
    auto key = [](const TangentCircle& s)
    {
        const double scale = std::max({1.0, std::abs(s.c.x), std::abs(s.c.y), std::abs(s.c.r)});
        const double eps = 1e-6 * scale;
        return std::make_tuple(
            std::llround(s.c.x/eps),
            std::llround(s.c.y/eps),
            std::llround(s.c.r/eps));
    };

    std::sort(sols.begin(), sols.end(),[&](const TangentCircle& a, const TangentCircle& b)
    {return key(a) < key(b);});

    sols.erase(std::unique(sols.begin(), sols.end(),[&](const TangentCircle& a, const TangentCircle& b)
    {return key(a) == key(b);}),sols.end());

    return sols;
}

bool modeUsesLine(DrawMode mode, int slot)
{
    switch (mode)
    {
    case DrawMode::LLL: return true;
    case DrawMode::TLL: return slot > 0;
    case DrawMode::TTL: return slot == 2;
    case DrawMode::LLP: return slot < 2;
    case DrawMode::TLP: return slot == 1;
    case DrawMode::LPP: return slot == 0;
    default: return false;
    }
}

bool modeUsesPolygon(DrawMode mode, int slot)
{
    switch (mode)
    {
    case DrawMode::TTP: return slot == 2;
    case DrawMode::LLP: return slot == 2;
    case DrawMode::TLP: return slot == 2;
    case DrawMode::CPP: return slot > 0;
    case DrawMode::LPP: return slot > 0;
    case DrawMode::PPP: return true;
    default: return false;
    }
}

bool modeHasPolygon(DrawMode md)
{
    for (int i = 0; i < 3; ++i)
        if (modeUsesPolygon(md, i))
            return true;
    return false;
}

bool modeUsesCircle(DrawMode mode, int slot)
{
    if (mode == DrawMode::TTT)
        return true;
    if (mode == DrawMode::TTR)
        return slot < 2;
    if (mode == DrawMode::TTP)
        return slot < 2;
    if (mode == DrawMode::TLL || mode == DrawMode::TLP || mode == DrawMode::CPP)
        return slot == 0;
    if (mode == DrawMode::TTL)
        return slot < 2;
    return false;
}

DrawMode modeAt(int n)
{
    switch (n)
    {
    case 1: return DrawMode::TTR;
    case 2: return DrawMode::LLL;
    case 3: return DrawMode::TLL;
    case 4: return DrawMode::TTL;
    case 5: return DrawMode::TTP;
    case 6: return DrawMode::LLP;
    case 7: return DrawMode::TLP;
    case 8: return DrawMode::CPP;
    case 9: return DrawMode::LPP;
    case 10: return DrawMode::PPP;
    default: return DrawMode::TTT;
    }
}

int polygonCountForSlot(DrawMode md, int slot)
{
    int number = 0;
    for (int i = 0; i <= slot; ++i)
        if (modeUsesPolygon(md, i))
            ++number;
    return number;
}

Line polygonEdgeLine(const Polygon& polygon, int edgeIndex)
{
    const QPointF& start = polygon.vertices[static_cast<size_t>(edgeIndex)];
    const QPointF& end = polygon.vertices[static_cast<size_t>((edgeIndex + 1) % polygon.vertices.size())];
    const double dx = end.x() - start.x();
    const double dy = end.y() - start.y();
    const double length = std::sqrt(dx * dx + dy * dy);
    const double a = -dy / length;
    const double b = dx / length;
    return {a, b, -(a * start.x() + b * start.y())};
}

bool polygonTangent(const Circle& circle, const Polygon& polygon, int edgeIndex, int side, double eps = 1e-6)
{
    if (edgeIndex < 0 || edgeIndex >= static_cast<int>(polygon.vertices.size()))
        return false;
    const Line contactLine = polygonEdgeLine(polygon, edgeIndex);
    const double signedDistance = contactLine.a * circle.x + contactLine.b * circle.y + contactLine.c;
    const double scale = std::max(1.0, std::max(circle.r, std::abs(signedDistance)));
    const double tolerance = eps * scale;
    if (std::abs(signedDistance - side * circle.r) > tolerance)
        return false;

    const QPointF& start = polygon.vertices[static_cast<size_t>(edgeIndex)];
    const QPointF& end = polygon.vertices[static_cast<size_t>((edgeIndex + 1) % polygon.vertices.size())];
    const double dx = end.x() - start.x();
    const double dy = end.y() - start.y();
    const double lengthSquared = dx * dx + dy * dy;
    const double contactX = circle.x - side * circle.r * contactLine.a;
    const double contactY = circle.y - side * circle.r * contactLine.b;
    const double projection = ((contactX - start.x()) * dx + (contactY - start.y()) * dy) / lengthSquared;
    if (projection < -tolerance || projection > 1.0 + tolerance)
        return false;
    if (side > 0)
    {
        for (size_t i = 0; i < polygon.vertices.size(); ++i)
        {
            const Line edge = polygonEdgeLine(polygon, static_cast<int>(i));
            const double distance = edge.a * circle.x + edge.b * circle.y + edge.c;
            if (distance < circle.r - tolerance)
                return false;
        }
    }
    else
    {
        for (size_t i = 0; i < polygon.vertices.size(); ++i)
        {
            if (static_cast<int>(i) == edgeIndex)
                continue;

            const Line edge = polygonEdgeLine(polygon, static_cast<int>(i));
            const double distance = edge.a * circle.x + edge.b * circle.y + edge.c;
            if (distance > tolerance && distance < circle.r - tolerance)
            {
                const QPointF& p1 = polygon.vertices[i];
                const QPointF& p2 = polygon.vertices[(i + 1) % polygon.vertices.size()];
                const double dx = p2.x() - p1.x();
                const double dy = p2.y() - p1.y();
                const double lengthSquared = dx * dx + dy * dy;
                if (lengthSquared < 1e-12) continue;
                const double projection = ((circle.x - p1.x()) * dx + (circle.y - p1.y()) * dy) / lengthSquared;

                if (projection > -tolerance && projection < 1.0 + tolerance)
                {
                    return false;
                }
            }
        }
    }
    return true;
}

double Circle::area() const
{
    const double radius = std::abs(r);
    return std::acos(-1.0) * radius * radius;
}

double Circle::perimeter() const
{
    return 2.0 * std::acos(-1.0) * std::abs(r);
}

double Polygon::area() const
{
    if (vertices.size() < 3)
        return 0.0;

    double twiceArea = 0.0;
    for (size_t i = 0; i < vertices.size(); ++i)
    {
        const QPointF& current = vertices[i];
        const QPointF& next = vertices[(i + 1) % vertices.size()];
        twiceArea += current.x() * next.y() - next.x() * current.y();
    }
    return std::abs(twiceArea) * 0.5;
}

double Polygon::perimeter() const
{
    if (vertices.size() < 3)
        return 0.0;

    double total = 0.0;
    for (size_t i = 0; i < vertices.size(); ++i)
        total += QLineF(vertices[i], vertices[(i + 1) % vertices.size()]).length();
    return total;
}

double niceGridStep(double minimumStep)
{
    if (!std::isfinite(minimumStep) || minimumStep <= 1.0)
        return 1.0;

    const double magnitude = std::pow(10.0, std::floor(std::log10(minimumStep)));
    const double fraction = minimumStep / magnitude;
    const double niceFraction = fraction <= 1.0 ? 1.0 : fraction <= 2.0 ? 2.0 : fraction <= 5.0 ? 5.0 : 10.0;
    return niceFraction * magnitude;
}

int circleSign(const Circle& sol, const Circle& known)
{
    const double dx = sol.x - known.x;
    const double dy = sol.y - known.y;
    const double centerDistance = std::sqrt(dx * dx + dy * dy);
    const double outsideError = std::abs(centerDistance - (sol.r + known.r));
    const double insideError = std::abs(centerDistance - std::abs(sol.r - known.r));
    return outsideError < insideError ? 1 : -1;
}

struct MatchData
{
    const std::array<Circle, 3>& circles;
    const std::array<Line, 3>& lines;
    const std::array<Polygon, 3>& polygons;
    DrawMode mode;
};

struct ContactData
{
    MatchData match;
    TangentCircle solution;
    int signs[3];
    int edges[3];
};

bool solutionMatches(const MatchData& data, const TangentCircle& sol);

bool findPolygonContacts(int slot, ContactData& data)
{
    if (slot == 3)
        return solutionMatches(data.match, data.solution);

    if (!modeUsesPolygon(data.match.mode, slot))
        return findPolygonContacts(slot + 1, data);

    const Polygon& polygon = data.match.polygons[static_cast<size_t>(slot)];
    for (size_t edge = 0; edge < polygon.vertices.size(); ++edge)
    {
        data.edges[slot] = static_cast<int>(edge);
        for (int side : {1, -1})
        {
            data.signs[slot] = side;
            data.solution.s1 = data.signs[0];
            data.solution.s2 = data.signs[1];
            data.solution.s3 = data.signs[2];
            data.solution.e1 = data.edges[0];
            data.solution.e2 = data.edges[1];
            data.solution.e3 = data.edges[2];
            if (findPolygonContacts(slot + 1, data))
                return true;
        }
    }

    data.edges[slot] = -1;
    return false;
}

class VertexEditor : public QScrollArea
{
public:
    explicit VertexEditor(MainWindow* mainWindow, QWidget* parent = nullptr)
        : QScrollArea(parent), m_mainWindow(mainWindow)
    {
        setWidgetResizable(true);
        setFrameShape(QFrame::StyledPanel);
        setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
        setMinimumHeight(80);
        setMaximumHeight(150);

        QWidget* container = new QWidget(this);
        m_layout = new QGridLayout(container);
        m_layout->setContentsMargins(2, 2, 2, 2);
        m_layout->setHorizontalSpacing(10);
        m_layout->setVerticalSpacing(2);
        m_layout->setColumnStretch(1, 1);
        m_layout->setColumnStretch(2, 1);
        setWidget(container);
    }

    void setVertexCount(int count)
    {
        while (m_x.count() > count)
        {
            const int row = m_x.count() - 1;
            QWidget* widgets[] = {m_labels[row], m_x[row], m_y[row]};
            for (QWidget* w : widgets)
            {
                m_layout->removeWidget(w);
                delete w;
            }
            m_labels.removeLast();
            m_x.removeLast();
            m_y.removeLast();
        }
        while (m_x.count() < count)
        {
            const int row = m_x.count();
            QLabel* label = new QLabel(QString("顶点 %1").arg(row + 1));
            QDoubleSpinBox* x = new QDoubleSpinBox;
            x->setRange(-1000.0, 1000.0);
            x->setDecimals(4);
            QDoubleSpinBox* y = new QDoubleSpinBox;
            y->setRange(-1000.0, 1000.0);
            y->setDecimals(4);
            m_layout->addWidget(label, row, 0);
            m_layout->addWidget(x, row, 1);
            m_layout->addWidget(y, row, 2);
            m_labels.append(label);
            m_x.append(x);
            m_y.append(y);
            connect(x, &QDoubleSpinBox::valueChanged, m_mainWindow, &MainWindow::onPolygonVertex);
            connect(y, &QDoubleSpinBox::valueChanged, m_mainWindow, &MainWindow::onPolygonVertex);
        }
    }

    int vertexCount() const { return m_x.count(); }

    QPointF vertex(int row) const { return {m_x[row]->value(), m_y[row]->value()}; }

    bool hasInput(QObject* obj) const
    {
        for (int i = 0; i < m_x.count(); ++i)
        {
            if (m_x[i] == obj || m_y[i] == obj)
                return true;
        }
        return false;
    }

    void setVertex(int row, const QPointF& value)
    {
        m_x[row]->setValue(value.x());
        m_y[row]->setValue(value.y());
    }

private:
    MainWindow* m_mainWindow = nullptr;
    QGridLayout* m_layout = nullptr;
    QList<QLabel*> m_labels;
    QList<QDoubleSpinBox*> m_x;
    QList<QDoubleSpinBox*> m_y;
};

QString sideName(double a, double b)
{
    const double deg = std::atan2(b, a) * 180.0 / M_PI;  // -180 ~ 180
    if (deg >= -22.5 && deg < 22.5)    return "右侧";
    if (deg >=  22.5 && deg < 67.5)    return "右上侧";
    if (deg >=  67.5 && deg < 112.5)   return "上侧";
    if (deg >= 112.5 && deg < 157.5)   return "左上侧";
    if (deg >= 157.5 || deg < -157.5)  return "左侧";
    if (deg >= -157.5 && deg < -112.5) return "左下侧";
    if (deg >= -112.5 && deg < -67.5)  return "下侧";
    return "右下侧";  // -67.5 ~ -22.5
}

bool validLine(const Line& line)
{
    return std::sqrt(line.a * line.a + line.b * line.b) > 0.5;
}

int lineNumberForSlot(DrawMode mode, int slot)
{
    int number = 0;
    for (int i = 0; i <= slot; ++i)
        if (modeUsesLine(mode, i))
            ++number;
    return number;
}

int polygonEdgeForSlot(const TangentCircle& solution, int slot)
{
    if (slot == 0)
        return solution.e1;
    if (slot == 1)
        return solution.e2;
    return solution.e3;
}

bool solutionMatches(const MatchData& data, const TangentCircle& sol)
{
    if (data.mode == DrawMode::TTR)
    {
        const double targetRadius = data.circles[2].r;
        const double tolerance = 1e-6 * std::max(1.0, std::abs(targetRadius));
        if (std::abs(sol.c.r - targetRadius) > tolerance)
            return false;
        return tangent(sol.c, data.circles[0], sol.s1) &&tangent(sol.c, data.circles[1], sol.s2);
    }
    if (data.mode == DrawMode::TTT)
        return solution(data.circles[0], data.circles[1], data.circles[2], sol);

    const int signs[] = {sol.s1, sol.s2, sol.s3};
    for (int i = 0; i < 3; ++i)
    {
        if (modeUsesLine(data.mode, i))
        {
            if (!tangent(sol.c, data.lines[static_cast<size_t>(i)]))
                return false;
        }
        else if (modeUsesPolygon(data.mode, i))
        {
            const int edge = i == 0 ? sol.e1 : i == 1 ? sol.e2 : sol.e3;
            if (!polygonTangent(sol.c, data.polygons[static_cast<size_t>(i)], edge, signs[i]))
                return false;
        }
        else if (!tangent(sol.c, data.circles[static_cast<size_t>(i)], signs[i]))
        {
            return false;
        }
    }
    return true;
}

struct Constraint
{
    bool isLine;
    bool isPolygon;
    Circle circle;
    Line line;
    int sign;
};

struct SolveData
{
    Circle c1;
    Circle c2;
    Circle c3;
    std::array<Line, 3> lines;
    DrawMode mode;
    std::array<Polygon, 3> polygons;
    std::array<int, 3> edges;
};

struct CandidateCheck
{
    std::vector<TangentCircle>& results;
    const std::array<Constraint, 3>& constraints;
    const std::array<Polygon, 3>& polygons;
    const std::array<int, 3>& edges;
};

void addCandidate(const CandidateCheck& check, double x, double y, double radius)
{
    if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(radius) || radius <= 1e-9)
        return;

    TangentCircle candidate{{x, y, radius},check.constraints[0].sign, check.constraints[1].sign,check.constraints[2].sign};
    for (int i = 0; i < 3; ++i)
    {
        bool valid;
        if (check.constraints[i].isPolygon)
            valid = polygonTangent(candidate.c, check.polygons[static_cast<size_t>(i)],check.edges[static_cast<size_t>(i)], check.constraints[i].sign);
        else if (check.constraints[i].isLine)
            valid = tangent(candidate.c, check.constraints[i].line);
        else
            valid = tangent(candidate.c, check.constraints[i].circle, check.constraints[i].sign);
        if (!valid)
            return;
    }

    for (const TangentCircle& existing : check.results)
    {
        const double dx = existing.c.x - x;
        const double dy = existing.c.y - y;
        if (std::sqrt(dx * dx + dy * dy) < 1e-6 &&std::abs(existing.c.r - radius) < 1e-6)
            return;
    }

    candidate.e1 = check.edges[0];
    candidate.e2 = check.edges[1];
    candidate.e3 = check.edges[2];
    check.results.push_back(candidate);
}

void addDir(const CandidateCheck& check, const std::array<double, 3>& point,const std::array<double, 3>& direction, double t)
{
    addCandidate(check,point[0] + t * direction[0],point[1] + t * direction[1],point[2] + t * direction[2]);
}

std::vector<TangentCircle> solveCombo(const SolveData& data)
{
    std::vector<TangentCircle> results;
    for (int mask = 0; mask < 8; ++mask)
    {
        std::array<Constraint, 3> constraints;
        int circleCount = 0;
        int anchor = -1;
        for (int i = 0; i < 3; ++i)
        {
            const int sign = (mask & (1 << i)) ? 1 : -1;
            const bool polygonConstraint = modeUsesPolygon(data.mode, i);
            const bool linearConstraint = modeUsesLine(data.mode, i) || polygonConstraint;
            Circle circle;
            if (i == 0)
                circle = data.c1;
            else if (i == 1)
                circle = data.c2;
            else
                circle = data.c3;
            constraints[i] = {linearConstraint, polygonConstraint, circle, data.lines[i], sign};
            if (!linearConstraint)
            {
                if (anchor < 0)
                    anchor = i;
                ++circleCount;
            }
        }
        const CandidateCheck check{results, constraints, data.polygons, data.edges};

        std::vector<std::array<double, 4>> equations;
        for (const Constraint& constraint : constraints)
        {
            if (constraint.isLine)
            {
                equations.push_back({constraint.line.a, constraint.line.b,-static_cast<double>(constraint.sign), -constraint.line.c});
            }
        }

        if (anchor >= 0)
        {
            const Circle& base = constraints[anchor].circle;
            const double baseK = base.x * base.x + base.y * base.y - base.r * base.r;
            for (int i = 0; i < 3; ++i)
            {
                if (constraints[i].isLine || i == anchor)
                    continue;
                const Circle& circle = constraints[i].circle;
                const double k = circle.x * circle.x + circle.y * circle.y - circle.r * circle.r;
                equations.push_back({-2.0 * circle.x + 2.0 * base.x,-2.0 * circle.y + 2.0 * base.y, -2.0 * constraints[i].sign * circle.r + 2.0 * constraints[anchor].sign * base.r, -(k - baseK)});
            }
        }

        if (circleCount == 0)
        {
            if (equations.size() != 3)
                continue;
            double matrix[3][4];
            for (int row = 0; row < 3; ++row)
                for (int col = 0; col < 4; ++col)
                    matrix[row][col] = equations[row][col];
            bool singular = false;
            for (int col = 0; col < 3; ++col)
            {
                int pivot = col;
                for (int row = col + 1; row < 3; ++row)
                    if (std::abs(matrix[row][col]) > std::abs(matrix[pivot][col]))
                        pivot = row;
                if (std::abs(matrix[pivot][col]) < 1e-9)
                {
                    singular = true;
                    break;
                }
                for (int j = col; j < 4; ++j)
                    std::swap(matrix[col][j], matrix[pivot][j]);
                const double divisor = matrix[col][col];
                for (int j = col; j < 4; ++j)
                    matrix[col][j] /= divisor;
                for (int row = 0; row < 3; ++row)
                {
                    if (row == col)
                        continue;
                    const double factor = matrix[row][col];
                    for (int j = col; j < 4; ++j)
                        matrix[row][j] -= factor * matrix[col][j];
                }
            }
            if (!singular)
            {
                addCandidate(check, matrix[0][3], matrix[1][3], matrix[2][3]);
            }
            continue;
        }

        if (equations.size() != 2)
            continue;
        const std::array<double, 4>& first = equations[0];
        const std::array<double, 4>& second = equations[1];
        const std::array<double, 3> direction
        {
            first[1] * second[2] - first[2] * second[1],
            first[2] * second[0] - first[0] * second[2],
            first[0] * second[1] - first[1] * second[0]
        };
        const double directionLength = std::sqrt(direction[0] * direction[0] +direction[1] * direction[1] + direction[2] * direction[2]);
        if (directionLength < 1e-12)
            continue;

        double largestDeterminant = 0;
        int firstColumn = 0;
        int secondColumn = 1;
        for (int i = 0; i < 3; ++i)
        {
            for (int j = i + 1; j < 3; ++j)
            {
                const double determinant = first[i] * second[j] - first[j] * second[i];
                if (std::abs(determinant) > largestDeterminant)
                {
                    largestDeterminant = std::abs(determinant);
                    firstColumn = i;
                    secondColumn = j;
                }
            }
        }
        if (largestDeterminant < 1e-12)
            continue;
        std::array<double, 3> point{0, 0, 0};
        point[firstColumn] = (first[3] * second[secondColumn] - first[secondColumn] * second[3]) / (first[firstColumn] * second[secondColumn] - first[secondColumn] * second[firstColumn]);
        point[secondColumn] = (first[firstColumn] * second[3] - first[3] * second[firstColumn]) / (first[firstColumn] * second[secondColumn] - first[secondColumn] * second[firstColumn]);

        const Circle& base = constraints[anchor].circle;
        const double signedRadius = constraints[anchor].sign * base.r;
        const double dx = point[0] - base.x;
        const double dy = point[1] - base.y;
        const double radiusOffset = point[2] + signedRadius;
        const double qa = direction[0] * direction[0] + direction[1] * direction[1] - direction[2] * direction[2];
        const double qb = 2.0 * (dx * direction[0] + dy * direction[1] - radiusOffset * direction[2]);
        const double qc = dx * dx + dy * dy - radiusOffset * radiusOffset;
        if (std::abs(qa) < 1e-12)
        {
            if (std::abs(qb) > 1e-12)
                addDir(check, point, direction, -qc / qb);
            continue;
        }
        double disc = qb * qb - 4.0 * qa * qc;
        if (disc < -1e-9)
            continue;
        disc = std::max(0.0, disc);
        const double root = std::sqrt(disc);
        addDir(check, point, direction, (-qb + root) / (2.0 * qa));
        if (root > 1e-12)
            addDir(check, point, direction, (-qb - root) / (2.0 * qa));
    }

    return results;
}

void solveEdges(int slot, SolveData& data, std::vector<TangentCircle>& results)
{
    if (slot == 3)
    {
        std::vector<TangentCircle> solutions = solveCombo(data);
        results.insert(results.end(), solutions.begin(), solutions.end());
        return;
    }

    if (!modeUsesPolygon(data.mode, slot))
    {
        solveEdges(slot + 1, data, results);
        return;
    }

    const Polygon& polygon = data.polygons[static_cast<size_t>(slot)];
    for (size_t edge = 0; edge < polygon.vertices.size(); ++edge)
    {
        data.edges[static_cast<size_t>(slot)] = static_cast<int>(edge);
        data.lines[static_cast<size_t>(slot)] = polygonEdgeLine(polygon, static_cast<int>(edge));
        solveEdges(slot + 1, data, results);
    }
    data.edges[static_cast<size_t>(slot)] = -1;
}

std::vector<TangentCircle> solveMix(SolveData& data)
{
    data.edges = {-1, -1, -1};
    std::vector<TangentCircle> results;
    solveEdges(0, data, results);
    return results;
}


CanvasWidget::CanvasWidget(QWidget* parent) : QWidget(parent)
{
    setMinimumSize(420, 420);
    setFocusPolicy(Qt::StrongFocus);
    setMouseTracking(true);
}

void CanvasWidget::scene(const SceneData& data)
{
    m_c1 = data.c1;
    m_c2 = data.c2;
    m_c3 = data.c3;
    m_lines = data.lines;
    m_polygons = data.polygons;
    m_sols = data.solutions;
    m_mode = data.mode;
    selSol = -1;
    resetView();
    update();
}

void CanvasWidget::setSelected(int index)
{
    selSol = (index >= 0 && index < static_cast<int>(m_sols.size())) ? index : -1;
    update();
}

bool CanvasWidget::remove(int index)
{
    if (index < 0 || index >= static_cast<int>(m_sols.size()))
        return false;

    m_sols.erase(m_sols.begin() + index);
    if (selSol == index)
        selSol = -1;
    else if (selSol > index)
        --selSol;
    update();
    return true;
}

void CanvasWidget::resetView()
{
    m_zoom = 1.0;
    m_pan  = QPointF(0, 0);
    update();
}

void CanvasWidget::setView(double zoom, const QPointF& pan)
{
    m_zoom = zoom;
    if (m_zoom < 0.05)
        m_zoom = 0.05;
    if (m_zoom > 200.0)
        m_zoom = 200.0;
    m_pan  = pan;
    update();
}

void CanvasWidget::setPolygons(const std::array<Polygon, 3>& polygons)
{
    m_polygons = polygons;
    update();
}

void CanvasWidget::setKnownCircles(const std::array<Circle, 3>& circles)
{
    m_c1 = circles[0];
    m_c2 = circles[1];
    m_c3 = circles[2];
    update();
}

QRectF CanvasWidget::worldBounds() const
{
    QRectF rc;
    bool hasBounds = false;
    const Circle circles[] = {m_c1, m_c2, m_c3};
    for (int i = 0; i < 3; ++i)
    {
        if (!modeUsesCircle(m_mode, i))
            continue;
        const Circle& circle = circles[i];
        const QRectF circleBounds(circle.x - circle.r, circle.y - circle.r, 2 * circle.r, 2 * circle.r);
        if (!hasBounds)
        {
            rc = circleBounds;
            hasBounds = true;
        }
        else
        {
            rc |= circleBounds;
        }
    }
    if (!hasBounds)
    {
        rc = QRectF(-20, -20, 40, 40);
        hasBounds = true;
    }

    for (const TangentCircle& s : m_sols)
        rc |= QRectF(s.c.x - s.c.r, s.c.y - s.c.r, 2 * s.c.r, 2 * s.c.r);
    if (modeHasPolygon(m_mode))
    {
        for (int i = 0; i < 3; ++i)
        {
            if (!modeUsesPolygon(m_mode, i))
                continue;
            for (const QPointF& vertex : m_polygons[static_cast<size_t>(i)].vertices)
            {
                const QRectF pointBounds(vertex.x(), vertex.y(), 0, 0);
                if (!hasBounds)
                {
                    rc = pointBounds;
                    hasBounds = true;
                }
                else
                {
                    rc |= pointBounds;
                }
            }
        }
    }

    double pad = std::max(rc.width(), rc.height()) * 0.15 + 1.0;
    return rc.adjusted(-pad, -pad, pad, pad);
}

QRectF CanvasWidget::viewRect() const
{
    return QRectF(rect()).adjusted(10, 10, -10, -10);
}

double CanvasWidget::viewScale() const
{
    QRectF world = worldBounds();
    QRectF view = viewRect();
    return std::min(view.width() / world.width(), view.height() / world.height()) * m_zoom;
}

QPointF CanvasWidget::worldToScreen(const QPointF& point) const
{
    QRectF world = worldBounds();
    QRectF view = viewRect();
    double scale = viewScale();
    return QPointF(view.center().x() + (point.x() - world.center().x()) * scale + m_pan.x(),
                   view.center().y() - (point.y() - world.center().y()) * scale + m_pan.y());
}

QPointF CanvasWidget::screenToWorld(const QPointF& point) const
{
    QRectF world = worldBounds();
    QRectF view = viewRect();
    double scale = viewScale();
    if (scale <= 0.0)
        return world.center();
    return QPointF(world.center().x() + (point.x() - view.center().x() - m_pan.x()) / scale,
                   world.center().y() - (point.y() - view.center().y() - m_pan.y()) / scale);
}

void CanvasWidget::drawGrid(QPainter* p, const QRectF& view) const
{
    const double scale = viewScale();
    auto toScreen = [&](double x, double y)
    {
        return worldToScreen(QPointF(x, y));
    };
    p->save();
    p->setClipRect(view);
    p->fillRect(view, Qt::white);

    const QPointF topLeft = screenToWorld(view.topLeft());
    const QPointF bottomRight = screenToWorld(view.bottomRight());
    const double minX = std::min(topLeft.x(), bottomRight.x());
    const double maxX = std::max(topLeft.x(), bottomRight.x());
    const double minY = std::min(topLeft.y(), bottomRight.y());
    const double maxY = std::max(topLeft.y(), bottomRight.y());
    QFont tickFont = p->font();
    tickFont.setPointSize(8);
    p->setFont(tickFont);
    const double unitStep = niceGridStep(std::max(1.0, 4.0 / scale));
    const double minorStep = scale >= 40.0 ? 0.1 : unitStep;
    auto drawGridLines = [&](double gridStep, const QColor& color, double width)
    {
        p->setPen(QPen(color, width));
        int startX = static_cast<int>(std::ceil(minX / gridStep));
        int endX = static_cast<int>(std::floor((maxX + gridStep * 1e-8) / gridStep));
        for (int i = startX; i <= endX; ++i)
        {
            double x = i * gridStep;
            const double sx = toScreen(x, 0).x();
            p->drawLine(QPointF(sx, view.top()), QPointF(sx, view.bottom()));
        }
        int startY = static_cast<int>(std::ceil(minY / gridStep));
        int endY = static_cast<int>(std::floor((maxY + gridStep * 1e-8) / gridStep));
        for (int i = startY; i <= endY; ++i)
        {
            double y = i * gridStep;
            const double sy = toScreen(0, y).y();
            p->drawLine(QPointF(view.left(), sy), QPointF(view.right(), sy));
        }
    };

    if (minorStep < unitStep)
        drawGridLines(minorStep, QColor(246, 247, 249), 1);//浅灰次网格线
    drawGridLines(unitStep, QColor(222, 227, 233), 1); //银灰主网格线
    p->setPen(QPen(QColor(90, 100, 110), 1.5));//深灰XY轴基准线
    if (minX <= 0 && maxX >= 0)
    {
        const double x0 = toScreen(0, 0).x();
        p->drawLine(QPointF(x0, view.top()), QPointF(x0, view.bottom()));
    }
    if (minY <= 0 && maxY >= 0)
    {
        const double y0 = toScreen(0, 0).y();
        p->drawLine(QPointF(view.left(), y0), QPointF(view.right(), y0));
    }

    const double labelStep = niceGridStep(std::max(unitStep, 32.0 / scale));
    int decimals = static_cast<int>(std::ceil(-std::log10(labelStep)));
    if (decimals < 0)
        decimals = 0;
    if (decimals > 6)
        decimals = 6;
    p->setPen(QColor(80, 90, 100));//灰色坐标轴刻度字
    int startLabelX = static_cast<int>(std::ceil(minX / labelStep));
    int endLabelX = static_cast<int>(std::floor((maxX + labelStep * 1e-8) / labelStep));
    for (int i = startLabelX; i <= endLabelX; ++i)
    {
        double x = i * labelStep;
        const double sx = toScreen(x, 0).x();
        p->drawText(QPointF(sx + 2, view.bottom() - 3), QString::number(x, 'f', decimals));
    }
    int startLabelY = static_cast<int>(std::ceil(minY / labelStep));
    int endLabelY = static_cast<int>(std::floor((maxY + labelStep * 1e-8) / labelStep));
    for (int i = startLabelY; i <= endLabelY; ++i)
    {
        double y = i * labelStep;
        const double sy = toScreen(0, y).y();
        p->drawText(QPointF(view.left() + 3, sy - 2), QString::number(y, 'f', decimals));
    }
    p->setPen(QColor(65, 75, 85));//深灰蓝XY
    p->drawText(QPointF(view.right() - 38, view.bottom() - 6), "X (cm)");
    p->drawText(QPointF(view.left() + 5, view.top() + 14), "Y (cm)");
    p->restore();
}

void CanvasWidget::drawEntities(QPainter* p, const QRectF& view) const
{
    if (modeHasPolygon(m_mode))
    {
        const QColor colors[] = {QColor(90, 120, 165), QColor(160, 105, 75), QColor(90, 155, 115)};//蓝色棕色绿色
        p->save();
        p->setClipRect(view);
        for (int i = 0; i < 3; ++i)
        {
            const Polygon& polygon = m_polygons[static_cast<size_t>(i)];
            if (!modeUsesPolygon(m_mode, i) || polygon.vertices.size() < 3)
                continue;
            QPolygonF polygonPath;
            for (const QPointF& vertex : polygon.vertices)
                polygonPath << worldToScreen(vertex);
            p->setPen(QPen(colors[i], 2));
            p->setBrush(QColor(colors[i].red(), colors[i].green(), colors[i].blue(), 28));
            p->drawPolygon(polygonPath);

            QPointF center;
            for (const QPointF& vertex : polygon.vertices)
                center += vertex;
            center /= static_cast<double>(polygon.vertices.size());
            const QPointF screenCenter = worldToScreen(center);
            const QString annotation = QString("P%1\n面积 %2 cm²\n周长 %3 cm")
                .arg(polygonCountForSlot(m_mode, i))
                .arg(polygon.area(), 0, 'f', 2)
                .arg(polygon.perimeter(), 0, 'f', 2);
            QRectF labelRect(screenCenter.x() - 65, screenCenter.y() - 29, 130, 58);
            if (view.width() >= labelRect.width() && view.height() >= labelRect.height())
            {
                double left = labelRect.left();
                double top = labelRect.top();
                if (left < view.left())
                    left = view.left();
                if (left > view.right() - labelRect.width())
                    left = view.right() - labelRect.width();
                if (top < view.top())
                    top = view.top();
                if (top > view.bottom() - labelRect.height())
                    top = view.bottom() - labelRect.height();
                labelRect.moveLeft(left);
                labelRect.moveTop(top);
            }
            else
            {
                labelRect = labelRect.intersected(view);
            }
            if (labelRect.width() > 0 && labelRect.height() > 0)
            {
                p->setPen(QPen(colors[i].darker(125), 1));
                p->setBrush(QColor(255, 255, 255, 220)); //标注框背景白色
                p->drawRoundedRect(labelRect, 4, 4);
                p->setPen(colors[i].darker(145));
                p->drawText(labelRect.adjusted(5, 3, -5, -3), Qt::AlignCenter, annotation);
            }
        }
        p->restore();
    }

    const QPointF bottomLeft = screenToWorld(QPointF(view.left(), view.bottom()));
    const QPointF topRight = screenToWorld(QPointF(view.right(), view.top()));
    const double worldMinX = std::min(bottomLeft.x(), topRight.x());
    const double worldMaxX = std::max(bottomLeft.x(), topRight.x());
    const double worldMinY = std::min(bottomLeft.y(), topRight.y());
    const double worldMaxY = std::max(bottomLeft.y(), topRight.y());
    p->save();
    p->setClipRect(view);
    for (int i = 0; i < 3; ++i)
    {
        if (!modeUsesLine(m_mode, i))
            continue;
        const Line& line = m_lines[static_cast<size_t>(i)];
        std::vector<QPointF> intersections;
        auto addIntersection = [&](double x, double y)
        {
            if (x < worldMinX - 1e-8 || x > worldMaxX + 1e-8|| y < worldMinY - 1e-8 || y > worldMaxY + 1e-8)
                return;
            for (const QPointF& point : intersections)
            {
                const double dx = point.x() - x;
                const double dy = point.y() - y;
                if (std::sqrt(dx * dx + dy * dy) < 1e-8)
                    return;
            }
            intersections.emplace_back(x, y);
        };
        if (std::abs(line.b) > 1e-12)
        {
            addIntersection(worldMinX, -(line.a * worldMinX + line.c) / line.b);
            addIntersection(worldMaxX, -(line.a * worldMaxX + line.c) / line.b);
        }
        if (std::abs(line.a) > 1e-12)
        {
            addIntersection(-(line.b * worldMinY + line.c) / line.a, worldMinY);
            addIntersection(-(line.b * worldMaxY + line.c) / line.a, worldMaxY);
        }
        if (intersections.size() >= 2)
        {
            p->setPen(QPen(QColor(0, 0, 0), 2));//黑色直线
            p->drawLine(worldToScreen(intersections[0]), worldToScreen(intersections[1]));
        }
    }
    p->restore();
}

void CanvasWidget::renderScene(QPainter* p) const
{
    p->setRenderHint(QPainter::Antialiasing);
    QRectF view = viewRect();
    double scale = viewScale();
    auto toScreen = [&](double x, double y)
    { return worldToScreen(QPointF(x, y)); };
    auto drawCircle = [&](const Circle& c, QColor color, double width, bool dashed)
    {
        QPen pen(color, width);
        if (dashed) pen.setStyle(Qt::DashLine);
        p->setPen(pen);
        p->setBrush(Qt::NoBrush);
        p->drawEllipse(toScreen(c.x, c.y), c.r * scale, c.r * scale);
    };
    auto drawCircleMeasurement = [&](const Circle& circle, const QString& name, const QColor& color)
    {
        const double area = circle.area();
        const double perimeter = circle.perimeter();
        const QPointF center = toScreen(circle.x, circle.y);
        const double radius = std::abs(circle.r) * scale;
        QRectF labelRect(center.x() - 80, center.y() - radius - 58, 160, 54);
        if (view.width() >= labelRect.width() && view.height() >= labelRect.height())
        {
            double left = labelRect.left();
            double top = labelRect.top();
            if (left < view.left())
                left = view.left();
            if (left > view.right() - labelRect.width())
                left = view.right() - labelRect.width();
            if (top < view.top())
                top = view.top();
            if (top > view.bottom() - labelRect.height())
                top = view.bottom() - labelRect.height();
            labelRect.moveLeft(left);
            labelRect.moveTop(top);
        }
        else
        {
            labelRect = labelRect.intersected(view);
        }
        if (labelRect.width() <= 0 || labelRect.height() <= 0)
            return;

        p->setPen(QPen(color.darker(125), 1));
        p->setBrush(QColor(255, 255, 255, 225)); //标注框背景白色
        p->drawRoundedRect(labelRect, 4, 4);
        p->setPen(color.darker(145));
        const QString annotation = QString("%1\n面积 %2 cm²\n周长 %3 cm").arg(name).arg(area, 0, 'f', 2).arg(perimeter, 0, 'f', 2);
        p->drawText(labelRect.adjusted(4, 2, -4, -2), Qt::AlignCenter, annotation);
    };
    auto drawCenter = [&](const Circle& c, QColor color)
    {
        QPointF center = toScreen(c.x, c.y);
        p->setPen(QPen(color, 1));
        p->drawLine(center + QPointF(-4, 0), center + QPointF(4, 0));
        p->drawLine(center + QPointF(0, -4), center + QPointF(0, 4));
    };

    drawGrid(p, view);
    drawEntities(p, view);
    const Circle circles[] = {m_c1, m_c2, m_c3};
    const std::array<Circle, 3> circleData{m_c1, m_c2, m_c3};
    const MatchData matchData{circleData, m_lines, m_polygons, m_mode};
    for (int i = 0; i < 3; ++i)
        if (modeUsesCircle(m_mode, i))
            drawCircle(circles[i], Qt::black, 2, false);

    for (size_t i = 0; i < m_sols.size(); ++i)
    {
        const TangentCircle& sol = m_sols[i];
        const bool ok = solutionMatches(matchData, sol);
        const bool selected = static_cast<int>(i) == selSol;
        const QColor color = selected ? QColor(45, 115, 230) : (ok ? QColor(0,160,0) : QColor(220,0,0));  //选中蓝色//通过绿色//失败红色
        const double width = selected ? 3.0 : (ok ? 1.5 : 2.0);
        drawCircle(sol.c, color, width, !selected && !ok);
    }

    for (int i = 0; i < 3; ++i)
    {
        if (modeUsesCircle(m_mode, i))
            drawCircleMeasurement(circles[i], QString("已知圆 %1").arg(i + 1), QColor(65, 75, 85));//深灰蓝
    }
    for (size_t i = 0; i < m_sols.size(); ++i)
    {
        const bool selected = static_cast<int>(i) == selSol;
        const QColor color = selected ? QColor(45, 115, 230) : QColor(0, 130, 0); //深绿
        drawCircleMeasurement(m_sols[i].c, QString("解圆 %1").arg(i + 1), color);
    }

    for (int i = 0; i < 3; ++i)
        if (modeUsesCircle(m_mode, i))
            drawCenter(circles[i], QColor(40, 40, 40));//圆心深灰
    for (size_t i = 0; i < m_sols.size(); ++i)
        drawCenter(m_sols[i].c, static_cast<int>(i) == selSol ? QColor(45, 115, 230) : QColor(0, 130, 0));
}

void CanvasWidget::paintEvent(QPaintEvent*)
{
    QPainter p(this);
    p.fillRect(rect(), Qt::white);
    renderScene(&p);
}

void CanvasWidget::wheelEvent(QWheelEvent* e)
{
    if (e->angleDelta().y() == 0)
    {
        e->ignore();
        return;
    }

    const double factor  = (e->angleDelta().y() > 0) ? 1.15 : (1.0 / 1.15);
    double newZoom = m_zoom * factor;
    if (newZoom < 0.05)
        newZoom = 0.05;
    if (newZoom > 200.0)
        newZoom = 200.0;
    if (std::abs(newZoom - m_zoom) < 1e-9)
    {
        e->accept();
        return;
    }

    QRectF view = QRectF(rect()).adjusted(10, 10, -10, -10);

    const QPointF mouse = e->position();

    const double ratio = newZoom / m_zoom;
    const double A = mouse.x() - view.center().x();
    const double B = mouse.y() - view.center().y();
    m_pan.setX(A * (1.0 - ratio) + m_pan.x() * ratio);
    m_pan.setY(B * (1.0 - ratio) + m_pan.y() * ratio);

    m_zoom = newZoom;
    update();
    e->accept();
}

void CanvasWidget::mousePressEvent(QMouseEvent* e)
{
    if (e->button() == Qt::LeftButton || e->button() == Qt::MiddleButton)
    {
        m_dragging = true;
        m_lastMousePos = e->position().toPoint();
        setFocus();
        setCursor(Qt::ClosedHandCursor);
        e->accept();
        return;
    }
    QWidget::mousePressEvent(e);
}

void CanvasWidget::mouseMoveEvent(QMouseEvent* e)
{
    if (m_dragging)
    {
        QPoint currentPos = e->position().toPoint();
        QPoint delta = currentPos - m_lastMousePos;
        m_pan += QPointF(delta);
        m_lastMousePos = currentPos;
        update();
        emit hoverInfoChanged(hoverInfo(currentPos));
        e->accept();
        return;
    }
    emit hoverInfoChanged(hoverInfo(e->position()));
    QWidget::mouseMoveEvent(e);
}

void CanvasWidget::mouseReleaseEvent(QMouseEvent* e)
{
    if (m_dragging && (e->button() == Qt::LeftButton || e->button() == Qt::MiddleButton))
    {
        m_dragging = false;
        unsetCursor();
        e->accept();
        return;
    }
    QWidget::mouseReleaseEvent(e);
}

void CanvasWidget::mouseDoubleClickEvent(QMouseEvent* e)
{
    if (e->button() == Qt::LeftButton)
    {
        resetView();
        e->accept();
        return;
    }
    QWidget::mouseDoubleClickEvent(e);
}

void CanvasWidget::leaveEvent(QEvent* e)
{
    emit hoverInfoChanged(QString());
    QWidget::leaveEvent(e);
}

QString CanvasWidget::hoverInfo(const QPointF& screenPoint) const
{
    const QPointF point = screenToWorld(screenPoint);
    double nearestDistance = std::numeric_limits<double>::infinity();
    QString nearestName;
    QString distanceDescription;

    auto consider = [&](const Circle& circle, const QString& name)
    {
        const double dx = point.x() - circle.x;
        const double dy = point.y() - circle.y;
        const double centerDistance = std::sqrt(dx * dx + dy * dy);
        const double circumferenceDistance = std::abs(centerDistance - circle.r);
        if (circumferenceDistance < nearestDistance)
        {
            nearestDistance = circumferenceDistance;
            nearestName = name;
            distanceDescription = "到圆周距离";
        }
    };

    const Circle circles[] = {m_c1, m_c2, m_c3};
    for (int i = 0; i < 3; ++i)
    {
        if (modeUsesCircle(m_mode, i))
            consider(circles[i], QString("已知圆 %1").arg(i + 1));
        if (modeUsesLine(m_mode, i) && validLine(m_lines[static_cast<size_t>(i)]))
        {
            const Line& line = m_lines[static_cast<size_t>(i)];
            const double distance = std::abs(line.a * point.x() + line.b * point.y() + line.c);
            if (distance < nearestDistance)
            {
                nearestDistance = distance;
                nearestName = QString("直线 %1").arg(lineNumberForSlot(m_mode, i));
                distanceDescription = "到直线距离";
            }
        }
    }
    for (size_t i = 0; i < m_sols.size(); ++i)
        consider(m_sols[i].c, QString("相切圆 %1").arg(i + 1));

    if (modeHasPolygon(m_mode))
    {
        for (int polygonIndex = 0; polygonIndex < 3; ++polygonIndex)
        {
            if (!modeUsesPolygon(m_mode, polygonIndex))
                continue;
            const Polygon& polygon = m_polygons[static_cast<size_t>(polygonIndex)];
            for (size_t i = 0; i < polygon.vertices.size(); ++i)
            {
                const QPointF& start = polygon.vertices[i];
                const QPointF& end = polygon.vertices[(i + 1) % polygon.vertices.size()];
                const double dx = end.x() - start.x();
                const double dy = end.y() - start.y();
                const double lengthSquared = dx * dx + dy * dy;
                if (lengthSquared < 1e-12)
                    continue;
                double projection = ((point.x() - start.x()) * dx + (point.y() - start.y()) * dy) / lengthSquared;
                if (projection < 0.0)
                    projection = 0.0;
                if (projection > 1.0)
                    projection = 1.0;
                const double nearX = point.x() - (start.x() + projection * dx);
                const double nearY = point.y() - (start.y() + projection * dy);
                const double distance = std::sqrt(nearX * nearX + nearY * nearY);
                if (distance < nearestDistance)
                {
                    nearestDistance = distance;
                    nearestName = QString("多边形%1边%2").arg(polygonCountForSlot(m_mode, polygonIndex)).arg(i + 1);
                    distanceDescription = "到边界距离";
                }
            }
        }
    } 
    if (nearestName.isEmpty() || !std::isfinite(nearestDistance))
    {
        return QString::asprintf("世界坐标: (%.4f, %.4f) | 最近对象: 无",point.x(), point.y());
    }
    return QString::asprintf("世界坐标: (%.4f, %.4f) | 最近对象: %s | %s: %.4f",
                             point.x(), point.y(),nearestName.toUtf8().constData(),
                             distanceDescription.toUtf8().constData(),nearestDistance);
}


MainWindow::MainWindow(QWidget* parent) : QMainWindow(parent)
{
    buildUi();
    setWindowTitle("比奥迪相切圆算法测试器V1.0");
    resize(1300, 850); //窗口
    onMode(0); // 初始化界面
}

void MainWindow::buildUi()
{
    QWidget* central = new QWidget(this);
    QHBoxLayout* rootLayout = new QHBoxLayout(central);

    QVBoxLayout* left = new QVBoxLayout();
    QGroupBox* modeBox = new QGroupBox("相切测试模式");
    QHBoxLayout* modeLayout = new QHBoxLayout(modeBox);
    modeCombo = new QComboBox();
    modeCombo->addItems({"三圆相切", "两圆定半径", "三线相切", "两线一圆相切", "两圆一线相切","两圆一多边形", "两线一多边形", "一圆一线一多边形","一圆两多边形", "一线两多边形", "三多边形"});
    modeLayout->addWidget(modeCombo);
    left->addWidget(modeBox);
    const char* names[3] = {"已知圆 1", "已知圆 2", "已知圆 3"};
    for (int i = 0; i < 3; ++i)
    {
        groupBoxes[i] = new QGroupBox(names[i]);
        QVBoxLayout* groupLayout = new QVBoxLayout(groupBoxes[i]);
        groupLayout->setContentsMargins(2, 2, 2, 2);
        groupLayout->setSpacing(0);

        entityEditors[i] = new QStackedWidget();
        QWidget* circlePage = new QWidget();
        QVBoxLayout* circlePageLayout = new QVBoxLayout(circlePage);
        QHBoxLayout* circleForm = new QHBoxLayout();
        const char* labels[3] = {"x", "y", "r"};
        for (int j = 0; j < 3; ++j)
        {
            inputs[i][j] = new QDoubleSpinBox();
            if (j == 2)
                inputs[i][j]->setRange(0.0, 1000.0);//半径非负
            else
                inputs[i][j]->setRange(-1000.0, 1000.0);
            inputs[i][j]->setDecimals(4);
            inputs[i][j]->setValue(j == 2 ? 1.0 : (i == 1 && j == 0 ? 4.0: (i == 2 && j == 1 ? 3.0 : 0.0)));
            circleForm->addWidget(new QLabel(labels[j]));
            circleForm->addWidget(inputs[i][j]);
            connect(inputs[i][j], &QDoubleSpinBox::valueChanged, this, &MainWindow::onCircle);
        }
        circlePageLayout->addLayout(circleForm);
        circleMeasurements[i] = new QLabel(circlePage);
        circlePageLayout->addWidget(circleMeasurements[i]);
        updateCircle(i);
        entityEditors[i]->addWidget(circlePage);

        QWidget* linePage = new QWidget();
        linePage->setToolTip("输入直线上两个不同点；正侧为从第一个点看向第二个点的左侧");
        QGridLayout* lineForm = new QGridLayout(linePage);
        const char* lineLabels[4] = {"x1", "y1", "x2", "y2"};
        const double defaults[3][4] =
            {
            {-3.0, -3.0, -3.0, 3.0},
            {-3.0, -3.0, 3.0, -3.0},
            {-3.0, 3.0, 3.0, -3.0}
        };
        for (int j = 0; j < 4; ++j)
        {
            lineInputs[i][j] = new QDoubleSpinBox();
            lineInputs[i][j]->setRange(-1000.0, 1000.0);
            lineInputs[i][j]->setDecimals(4);
            lineInputs[i][j]->setValue(defaults[i][j]);
            lineForm->addWidget(new QLabel(lineLabels[j]), j / 2, (j % 2) * 2);
            lineForm->addWidget(lineInputs[i][j], j / 2, (j % 2) * 2 + 1);
            connect(lineInputs[i][j], &QDoubleSpinBox::valueChanged, this, &MainWindow::onLine);
        }
        entityEditors[i]->addWidget(linePage);
        QWidget* polygonPage = new QWidget();
        QVBoxLayout* polygonPageLayout = new QVBoxLayout(polygonPage);
        QHBoxLayout* polygonCountLayout = new QHBoxLayout();
        polygonCountLayout->addWidget(new QLabel("边数："));
        polygonSide[i] = new QSpinBox();
        polygonSide[i]->setRange(3, 20);
        polygonSide[i]->setValue(4);
        polygonCountLayout->addWidget(polygonSide[i]);
        polygonCountLayout->addStretch();
        polygonPageLayout->addLayout(polygonCountLayout);

        polygonEditors[i] = new VertexEditor(this, polygonPage);
        polygonPageLayout->addWidget(polygonEditors[i]);

        const double centerX = i == 1 ? 5.0 : 0.0;
        const double centerY = i == 2 ? 5.0 : 0.0;
        const double xValues[] = {centerX - 2, centerX + 2, centerX + 2, centerX - 2};
        const double yValues[] = {centerY - 2, centerY - 2, centerY + 2, centerY + 2};
        polygonEditors[i]->setVertexCount(4);
        for (int v = 0; v < 4; ++v)
            polygonEditors[i]->setVertex(v, {xValues[v], yValues[v]});
        polygonVertices[i] = new QLabel(polygonPage);
        polygonPageLayout->addWidget(polygonVertices[i]);
        updatePolygon(i);

        connect(polygonSide[i], &QSpinBox::valueChanged, this, &MainWindow::onPolygonSide);
        entityEditors[i]->addWidget(polygonPage);
        groupLayout->addWidget(entityEditors[i]);
        left->addWidget(groupBoxes[i]);
    }

    QGroupBox* extBox = new QGroupBox("验证外部解");
    QHBoxLayout* extLayout = new QHBoxLayout(extBox);
    extX = new QDoubleSpinBox(); extX->setRange(-1000, 1000); extX->setDecimals(4);
    extY = new QDoubleSpinBox(); extY->setRange(-1000, 1000); extY->setDecimals(4);
    extR = new QDoubleSpinBox(); extR->setRange(0, 1000); extR->setDecimals(4); extR->setValue(1.0);

    extLayout->addWidget(new QLabel("X:")); extLayout->addWidget(extX);
    extLayout->addWidget(new QLabel("Y:")); extLayout->addWidget(extY);
    extLayout->addWidget(new QLabel("R:")); extLayout->addWidget(extR);
    verifyBtn = new QPushButton("验证");
    extLayout->addWidget(verifyBtn);
    left->addWidget(extBox);

    QHBoxLayout* btnRow  = new QHBoxLayout();
    QPushButton* solveBtn = new QPushButton("求解全部相切组合");
    QPushButton* svgBtn   = new QPushButton("导出 SVG");
    QPushButton* csvBtn   = new QPushButton("导出 CSV");
    QPushButton* resetBtn = new QPushButton("重置视图");
    btnRow->addWidget(solveBtn);
    btnRow->addWidget(svgBtn);
    btnRow->addWidget(csvBtn);
    btnRow->addWidget(resetBtn);
    left->addLayout(btnRow);

    table = new QTableWidget(0, 6);
    table->setHorizontalHeaderLabels({"切向", "x", "y", "R", "验证", "说明"});
    table->horizontalHeader()->setStretchLastSection(true);
    left->addWidget(table, 1);
    table->setMinimumHeight(200);//列表高度
    QWidget* leftWidget = new QWidget();
    leftWidget->setLayout(left);
    leftWidget->setMaximumWidth(1000); //加宽
    table->setColumnWidth(0, 160);
    table->setColumnWidth(1, 60);    //x
    table->setColumnWidth(2, 60);    //y
    table->setColumnWidth(3, 60);    //r
    table->setColumnWidth(4, 40);
    table->setColumnWidth(5, 170);

    canvas = new CanvasWidget();
    rootLayout->addWidget(leftWidget);
    rootLayout->addWidget(canvas, 1);
    setCentralWidget(central);

    connect(solveBtn, &QPushButton::clicked, this, &MainWindow::onSolve);
    connect(svgBtn,   &QPushButton::clicked, this, &MainWindow::Svg);
    connect(csvBtn,   &QPushButton::clicked, this, &MainWindow::Csv);
    connect(verifyBtn, &QPushButton::clicked, this, &MainWindow::onVerify);
    connect(resetBtn, &QPushButton::clicked, canvas, &CanvasWidget::resetView);
    connect(modeCombo, &QComboBox::currentIndexChanged, this, &MainWindow::onMode);
    connect(table, &QTableWidget::currentCellChanged, this, &MainWindow::onTable);
    connect(canvas, &CanvasWidget::hoverInfoChanged, this, &MainWindow::onCanvasHover);

    QShortcut* canDel = new QShortcut(QKeySequence(Qt::Key_Delete), canvas);
    canDel->setContext(Qt::WidgetShortcut);
    connect(canDel, &QShortcut::activated, this, &MainWindow::onDelete);

    QShortcut* tabDel = new QShortcut(QKeySequence(Qt::Key_Delete), table);
    tabDel->setContext(Qt::WidgetShortcut);
    connect(tabDel, &QShortcut::activated, this, &MainWindow::onDelete);
}

void MainWindow::onCircle(double value)
{
    Q_UNUSED(value);
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            if (inputs[i][j] == sender())
            {
                updateCircle(i);
                return;
            }
        }
    }
}
void MainWindow::onLine(double value)
{
    Q_UNUSED(value);
    const DrawMode mode = modeAt(modeCombo->currentIndex());
    const std::array<Line, 3> lines{readLine(0), readLine(1), readLine(2)};

    std::array<Polygon, 3> polygons;
    QString error;
    readPolygons(polygons, mode, error);

    canvas->scene({readCircle(0), readCircle(1), readCircle(2), {}, mode, lines, polygons});
    canvas->setSelected(-1);
}
void MainWindow::onPolygonSide(int count)
{
    int slot = -1;
    for (int i = 0; i < 3; ++i)
    {
        if (polygonSide[i] == sender())
        {
            slot = i;
            break;
        }
    }
    if (slot < 0)
        return;

    QList<QPointF> savedVertices;
    for (int row = 0; row < polygonEditors[slot]->vertexCount(); ++row)
        savedVertices.append(polygonEditors[slot]->vertex(row));

    polygonEditors[slot]->setVertexCount(count);
    for (int row = 0; row < savedVertices.count() && row < count; ++row)
        polygonEditors[slot]->setVertex(row, savedVertices[row]);
    updatePolygon(slot);
}

void MainWindow::onPolygonVertex(double value)
{
    Q_UNUSED(value);
    QObject* changedInput = sender();
    for (int i = 0; i < 3; ++i)
    {
        if (polygonEditors[i]->hasInput(changedInput))
        {
            updatePolygon(i);
            return;
        }
    }
}

void MainWindow::onTable(int currentRow, int currentColumn, int previousRow, int previousColumn)
{
    Q_UNUSED(currentColumn);
    Q_UNUSED(previousRow);
    Q_UNUSED(previousColumn);
    canvas->setSelected(currentRow);
}

void MainWindow::onCanvasHover(const QString& text)
{
    if (text.isEmpty())
        statusBar()->clearMessage();
    else
        statusBar()->showMessage(text);
}

void MainWindow::onMode(int index)
{
    updateInputsUi();
    table->setRowCount(0);
    lastSolutions.clear();
    const DrawMode mode = modeAt(index);
    const std::array<Line, 3> lines{readLine(0), readLine(1), readLine(2)};
    std::array<Polygon, 3> polygons;
    QString error;
    if (!readPolygons(polygons, mode, error))
        statusBar()->showMessage(error, 5000);
    canvas->scene({readCircle(0), readCircle(1), readCircle(2), {}, mode, lines, polygons});
    canvas->setSelected(-1);
}

void MainWindow::onDelete()
{
    const int row = table->currentRow();
    if (row < 0 || row >= static_cast<int>(lastSolutions.size()))
        return;
    if (!canvas->remove(row))
        return;

    lastSolutions.erase(lastSolutions.begin() + row);
    table->removeRow(row);

    if (lastSolutions.empty())
    {
        canvas->setSelected(-1);
        return;
    }

    const int nextRow = std::min(row, static_cast<int>(lastSolutions.size()) - 1);
    table->setCurrentCell(nextRow, 0);
    canvas->setSelected(nextRow);
}

void MainWindow::updateInputsUi()
{
    const DrawMode mode = modeAt(modeCombo->currentIndex());
    int circleNumber = 0;
    int lineNumber = 0;
    for (int i = 0; i < 3; ++i)
    {
        groupBoxes[i]->setEnabled(true);
        for (int j = 0; j < 3; ++j)
            inputs[i][j]->setEnabled(true);
        for (int j = 0; j < 4; ++j)
            lineInputs[i][j]->setEnabled(true);

        if (mode == DrawMode::TTR && i == 2)
        {
            groupBoxes[i]->setTitle("目标圆半径");
            entityEditors[i]->setCurrentIndex(0);
            inputs[i][0]->setEnabled(false);
            inputs[i][1]->setEnabled(false);
        }
        else if (modeUsesLine(mode, i))
        {
            groupBoxes[i]->setTitle(QString("直线 %1").arg(++lineNumber));
            entityEditors[i]->setCurrentIndex(1);
        }
        else if (modeUsesPolygon(mode, i))
        {
            groupBoxes[i]->setTitle(QString("多边形 %1").arg(polygonCountForSlot(mode, i)));
            entityEditors[i]->setCurrentIndex(2);
        }
        else
        {
            groupBoxes[i]->setTitle(QString("圆 %1").arg(++circleNumber));
            entityEditors[i]->setCurrentIndex(0);
        }
    }

    verifyBtn->setEnabled(true);
}

Circle MainWindow::readCircle(int i) const
{
    return { inputs[i][0]->value(), inputs[i][1]->value(), inputs[i][2]->value() };
}

Line MainWindow::readLine(int i) const
{
    const double x1 = lineInputs[i][0]->value();
    const double y1 = lineInputs[i][1]->value();
    const double x2 = lineInputs[i][2]->value();
    const double y2 = lineInputs[i][3]->value();
    const double dx = x2 - x1;
    const double dy = y2 - y1;
    const double length = std::sqrt(dx * dx + dy * dy);
    if (length < 1e-9)
        return {};
    const double a = -dy / length;
    const double b =  dx / length;
    return {a, b, -(a * x1 + b * y1)};
}

bool MainWindow::readPolygon(int slot, Polygon& polygon, QString& error) const
{
    polygon.vertices.clear();
    if (slot < 0 || slot >= 3)
    {
        error = "多边形槽位无效";
        return false;
    }

    VertexEditor* editor = polygonEditors[slot];
    if (editor->vertexCount() != polygonSide[slot]->value())
    {
        error = QString("多边形 %1 的边数与顶点数不一致").arg(polygonCountForSlot(modeAt(modeCombo->currentIndex()), slot));
        return false;
    }
    for (int i = 0; i < editor->vertexCount(); ++i)
        polygon.vertices.emplace_back(editor->vertex(i));

    if (polygon.vertices.size() < 3)
    {
        error = QString("多边形 %1 至少需要 3 个顶点").arg(polygonCountForSlot(modeAt(modeCombo->currentIndex()), slot));
        return false;
    }
    double twiceArea = 0;
    for (size_t i = 0; i < polygon.vertices.size(); ++i)
    {
        const QPointF& current = polygon.vertices[i];
        const QPointF& next = polygon.vertices[(i + 1) % polygon.vertices.size()];
        if (QLineF(current, next).length() < 1e-9)
        {
            error = QString("多边形 %1 不能有重合的相邻顶点").arg(polygonCountForSlot(modeAt(modeCombo->currentIndex()), slot));
            return false;
        }
        twiceArea += current.x() * next.y() - next.x() * current.y();
    }
    if (std::abs(twiceArea) < 1e-9)
    {
        error = QString("多边形 %1 面积必须大于 0").arg(polygonCountForSlot(modeAt(modeCombo->currentIndex()), slot));
        return false;
    }

    int orientation = 0;
    for (size_t i = 0; i < polygon.vertices.size(); ++i)
    {
        const QPointF& a = polygon.vertices[i];
        const QPointF& b = polygon.vertices[(i + 1) % polygon.vertices.size()];
        const QPointF& c = polygon.vertices[(i + 2) % polygon.vertices.size()];
        const double cross = (b.x() - a.x()) * (c.y() - b.y()) - (b.y() - a.y()) * (c.x() - b.x());
        if (std::abs(cross) < 1e-9)
        {
            error = QString("多边形 %1 的连续三个顶点共线（顶点 %2、%3、%4）")
                        .arg(polygonCountForSlot(modeAt(modeCombo->currentIndex()), slot))
                        .arg(i + 1).arg((i + 1) % polygon.vertices.size() + 1).arg((i + 2) % polygon.vertices.size() + 1);
            return false;
        }
        const int currentOrientation = cross > 0 ? 1 : -1;
        if (orientation != 0 && currentOrientation != orientation)
        {
            error = QString("多边形 %1 顶点必须按凸多边形边界顺序排列").arg(polygonCountForSlot(modeAt(modeCombo->currentIndex()), slot));
            return false;
        }
        orientation = currentOrientation;
    }
    if (twiceArea < 0)
        std::reverse(polygon.vertices.begin(), polygon.vertices.end());

    for (size_t i = 0; i < polygon.vertices.size(); ++i)
    {
        const QPointF& a = polygon.vertices[i];
        const QPointF& b = polygon.vertices[(i + 1) % polygon.vertices.size()];
        const double dx = b.x() - a.x();
        const double dy = b.y() - a.y();
        for (size_t j = 0; j < polygon.vertices.size(); ++j)
        {
            if (j == i || j == (i + 1) % polygon.vertices.size())
                continue;
            const QPointF& point = polygon.vertices[j];
            const double cross = dx * (point.y() - a.y()) - dy * (point.x() - a.x());
            if (cross <= 1e-9)
            {
                error = QString("多边形 %1 顶点必须按凸多边形边界顺序排列，且不能有重复/共线顶点")
                    .arg(polygonCountForSlot(modeAt(modeCombo->currentIndex()), slot));
                return false;
            }
        }
    }
    return true;
}

void MainWindow::updateCircle(int index)
{
    if (index < 0 || index >= 3 || !circleMeasurements[index] || !inputs[index][0] ||!inputs[index][1] || !inputs[index][2])
        return;

    const Circle circle = readCircle(index);
    circleMeasurements[index]->setText(QString("面积：%1 cm²    周长：%2 cm").arg(circle.area(), 0, 'f', 2).arg(circle.perimeter(), 0, 'f', 2));

    if (canvas && inputs[0][0] && inputs[1][0] && inputs[2][0])
        canvas->setKnownCircles({readCircle(0), readCircle(1), readCircle(2)});
}

void MainWindow::updatePolygon(int slot)
{
    if (slot < 0 || slot >= 3 || !polygonEditors[slot] || !polygonVertices[slot])
        return;

    Polygon polygon;
    for (int row = 0; row < polygonEditors[slot]->vertexCount(); ++row)
        polygon.vertices.push_back(polygonEditors[slot]->vertex(row));
    polygonVertices[slot]->setText(
        QString("面积：%1 cm²    周长：%2 cm").arg(polygon.area(), 0, 'f', 2).arg(polygon.perimeter(), 0, 'f', 2));

    if (canvas && polygonEditors[0] && polygonEditors[1] && polygonEditors[2])
    {
        std::array<Polygon, 3> polygons;
        for (int i = 0; i < 3; ++i)
        {
            for (int row = 0; row < polygonEditors[i]->vertexCount(); ++row)
                polygons[static_cast<size_t>(i)].vertices.push_back(polygonEditors[i]->vertex(row));
        }
        canvas->setPolygons(polygons);
    }
}

bool MainWindow::readPolygons(std::array<Polygon, 3>& polygons, DrawMode mode, QString& error) const
{
    for (int slot = 0; slot < 3; ++slot)
    {
        if (modeUsesPolygon(mode, slot) && !readPolygon(slot, polygons[static_cast<size_t>(slot)], error))
            return false;
    }
    return true;
}

void MainWindow::onSolve()
{
    const std::array<Circle, 3> circles{readCircle(0), readCircle(1), readCircle(2)};
    const std::array<Line, 3> lines{readLine(0), readLine(1), readLine(2)};
    const DrawMode mode = modeAt(modeCombo->currentIndex());
    const Circle& c1 = circles[0];
    const Circle& c2 = circles[1];
    const Circle& c3 = circles[2];
    std::array<Polygon, 3> polygons;
    QString polygonError;

    table->setRowCount(0);
    lastSolutions.clear();
    if (!readPolygons(polygons, mode, polygonError))
    {
        table->setRowCount(1);
        table->setItem(0, 0, new QTableWidgetItem("多边形输入错误"));
        table->setItem(0, 5, new QTableWidgetItem(polygonError));
        table->item(0, 5)->setForeground(QColor(200, 0, 0));//红
        statusBar()->showMessage(polygonError, 5000);
        canvas->scene({c1, c2, c3, {}, mode, lines, polygons});
        return;
    }
    canvas->scene({c1, c2, c3, {}, mode, lines, polygons});

    for (int i = 0; i < 3; ++i)
    {
        if (modeUsesLine(mode, i) && !validLine(lines[static_cast<size_t>(i)]))
        {
            table->setRowCount(1);
            table->setItem(0, 0, new QTableWidgetItem("输入错误"));
            table->setItem(0, 5, new QTableWidgetItem(QString("直线 %1 的两点不能重合").arg(lineNumberForSlot(mode, i))));
            table->item(0, 5)->setForeground(QColor(200, 0, 0));
            statusBar()->showMessage(QString("直线 %1 的两点不能重合").arg(lineNumberForSlot(mode, i)), 4000);
            return;
        }
    }

    if (mode == DrawMode::TTR)
    {
        lastSolutions = solve_ttr(c1, c2, c3.r);   //第三个框的r当目标半径
    }
    else if (mode == DrawMode::TTT)
    {
        lastSolutions = solve_ttt(c1, c2, c3);
    }
    else
    {
        SolveData solveData{circles[0], circles[1], circles[2], lines, mode, polygons, {-1, -1, -1}};
        lastSolutions = solveMix(solveData);
    }
    lastSolutions = dedupSolutions(std::move(lastSolutions));
    if (lastSolutions.empty())
    {
        table->setRowCount(1);
        table->setItem(0, 0, new QTableWidgetItem("无解"));
        table->setItem(0, 5, new QTableWidgetItem("当前参数下找不到相切圆"));
        table->item(0, 5)->setForeground(QColor(200,0,0));
    }
    else
    {
        fillTable(lastSolutions, mode, polygons);
    }

    canvas->scene({c1, c2, c3, lastSolutions, mode, lines, polygons});
    canvas->setSelected(lastSolutions.empty() ? -1 : 0);
    if (!lastSolutions.empty())
        table->setCurrentCell(0, 0);
}

void MainWindow::fillTable(const std::vector<TangentCircle>& sols, DrawMode mode, const std::array<Polygon, 3>& polygons)
{
    table->setRowCount(0);
    const std::array<Circle, 3> circles{readCircle(0), readCircle(1), readCircle(2)};
    const std::array<Line, 3> lines{readLine(0), readLine(1), readLine(2)};
    const MatchData matchData{circles, lines, polygons, mode};
    for (const TangentCircle& sol : sols)
    {
        const bool ok = solutionMatches(matchData, sol);

        int row = table->rowCount();
        table->insertRow(row);
            const int signs[] = {sol.s1, sol.s2, sol.s3};
            QStringList col0Labels;
            QStringList col5Labels;
            for (int i = 0; i < 3; ++i)
            {
                if (modeUsesLine(mode, i))
                {
                    const Line& line = lines[static_cast<size_t>(i)];
                    const int number = lineNumberForSlot(mode, i);
                    const QString side = signs[i] > 0 ? sideName(line.a, line.b) : sideName(-line.a, -line.b);
                    const QString shortSide = side.left(side.size() - 1);
                    col0Labels << QString("线%1%2").arg(number).arg(shortSide);
                    col5Labels << QString("直线%1的%2").arg(number).arg(side);
                }
                else if (modeUsesPolygon(mode, i))
                {
                    const int edge = polygonEdgeForSlot(sol, i);
                    const QString label = QString("多边形%1%2(边%3)").arg(polygonCountForSlot(mode, i)).arg(signs[i] > 0 ? "内切" : "外切").arg(edge + 1);
                    col0Labels << QString("P%1边%2").arg(polygonCountForSlot(mode, i)).arg(edge + 1);
                    col5Labels << label;
                }
                else if (modeUsesCircle(mode, i))
                {
                    const QString label = QString("圆%1%2").arg(i + 1).arg(signs[i] > 0 ? "外切" : "内切");
                    col0Labels << label;
                    col5Labels << label;
                }
            }
            table->setItem(row, 0, new QTableWidgetItem(col0Labels.join("，")));
            table->setItem(row, 5, new QTableWidgetItem(ok ? QString("圆心位于：%1").arg(col5Labels.join("，")) : "相切关系不成立"));

        table->setItem(row, 1, new QTableWidgetItem(QString::number(sol.c.x, 'f', 4)));
        table->setItem(row, 2, new QTableWidgetItem(QString::number(sol.c.y, 'f', 4)));
        table->setItem(row, 3, new QTableWidgetItem(QString::number(sol.c.r, 'f', 4)));
        table->setItem(row, 4, new QTableWidgetItem(ok ? "通过" : "失败"));
        table->item(row, 4)->setForeground(ok ? QColor(0,140,0) : QColor(200,0,0));//绿色
    }
}

void MainWindow::onVerify()
{
    const std::array<Circle, 3> circles{readCircle(0), readCircle(1), readCircle(2)};
    const std::array<Line, 3> lines{readLine(0), readLine(1), readLine(2)};
    const Circle& c1 = circles[0];
    const Circle& c2 = circles[1];
    const Circle& c3 = circles[2];
    Circle extSol{extX->value(), extY->value(), extR->value()};
    const DrawMode mode = modeAt(modeCombo->currentIndex());
    std::array<Polygon, 3> polygons;
    QString polygonError;

    table->setRowCount(0);
    lastSolutions.clear();
    if (!readPolygons(polygons, mode, polygonError))
    {
        table->setRowCount(1);
        table->setItem(0, 0, new QTableWidgetItem("多边形输入错误"));
        table->setItem(0, 5, new QTableWidgetItem(polygonError));
        table->item(0, 5)->setForeground(QColor(200, 0, 0));
        statusBar()->showMessage(polygonError, 5000);
        canvas->scene({c1, c2, c3, {}, mode, lines, polygons});
        return;
    }
    canvas->scene({c1, c2, c3, {}, mode, lines, polygons});
    for (int i = 0; i < 3; ++i)
    {
        if (modeUsesLine(mode, i) && !validLine(lines[static_cast<size_t>(i)]))
        {
            table->setRowCount(1);
            table->setItem(0, 0, new QTableWidgetItem("输入错误"));
            table->setItem(0, 5, new QTableWidgetItem(QString("直线 %1 的两点不能重合").arg(lineNumberForSlot(mode, i))));
            table->item(0, 5)->setForeground(QColor(200, 0, 0));
            statusBar()->showMessage(QString("直线 %1 的两点不能重合").arg(lineNumberForSlot(mode, i)), 4000);
            return;
        }
    }

    ContactData check{{circles, lines, polygons, mode},TangentCircle{extSol, 1, 1, 1},{1, 1, 1},{-1, -1, -1}};
    for (int i = 0; i < 3; ++i)
    {
        if (modeUsesLine(mode, i))
        {
            const Line& line = lines[static_cast<size_t>(i)];
            check.signs[i] = line.a * extSol.x + line.b * extSol.y + line.c >= 0 ? 1 : -1;
        }
        else if (modeUsesCircle(mode, i))
        {
            check.signs[i] = circleSign(extSol, circles[static_cast<size_t>(i)]);
        }
    }

    check.solution = {extSol, check.signs[0], check.signs[1], check.signs[2]};
    const bool ok = findPolygonContacts(0, check);
    TangentCircle& sol = check.solution;
    if (!ok)
    {
        sol.s1 = check.signs[0];
        sol.s2 = check.signs[1];
        sol.s3 = check.signs[2];
        sol.e1 = check.edges[0];
        sol.e2 = check.edges[1];
        sol.e3 = check.edges[2];
    }

    table->setRowCount(1);
        QStringList col0Labels;
        QStringList col5Labels;
        for (int i = 0; i < 3; ++i)
        {
            if (modeUsesLine(mode, i))
            {
                const Line& line = lines[static_cast<size_t>(i)];
                const int number = lineNumberForSlot(mode, i);
                const QString side = check.signs[i] > 0 ? sideName(line.a, line.b) : sideName(-line.a, -line.b);
                const QString shortSide = side.left(side.size() - 1);
                col0Labels << QString("线%1%2").arg(number).arg(shortSide);
                col5Labels << QString("直线%1的%2").arg(number).arg(side);
            }
            else if (modeUsesPolygon(mode, i))
            {
                const int edge = polygonEdgeForSlot(sol, i);
                const QString label = QString("多边形%1%2(边%3)").arg(polygonCountForSlot(mode, i)).arg(check.signs[i] > 0 ? "内切" : "外切").arg(edge + 1);
                col0Labels << QString("P%1边%2").arg(polygonCountForSlot(mode, i)).arg(edge + 1);
                col5Labels << label;
            }
            else if (modeUsesCircle(mode, i))
            {
                const QString label = QString("圆%1%2").arg(i + 1).arg(check.signs[i] > 0 ? "外切" : "内切");
                col0Labels << label;
                col5Labels << label;
            }
        }
        table->setItem(0, 0, new QTableWidgetItem(col0Labels.join("，")));
        const QString detailText = ok? QString("圆心位于：%1").arg(col5Labels.join("，")): QString("相切关系不成立");

        table->setItem(0, 1, new QTableWidgetItem(QString::number(extSol.x, 'f', 4)));
        table->setItem(0, 2, new QTableWidgetItem(QString::number(extSol.y, 'f', 4)));
        table->setItem(0, 3, new QTableWidgetItem(QString::number(extSol.r, 'f', 4)));
        table->setItem(0, 4, new QTableWidgetItem(ok ? "通过" : "失败"));
        table->item(0, 4)->setForeground(ok ? QColor(0,140,0) : QColor(200,0,0));

        QString modeText;
        if (mode == DrawMode::TTR)
        {
            modeText = ok ? QString("外部解与圆1、圆2相切"): QString("外部解与圆1、圆2不相切");
        }
        else if (mode == DrawMode::TTT)
        {
            modeText = ok ? QString("外部解正确"): QString("外部解存在误差或完全不相切");
        }
        else
        {
            modeText = ok ? QString("外部解与直线/圆/多边形相切") : QString("外部解与直线/圆/多边形不相切");
        }

        table->setItem(0, 5, new QTableWidgetItem(detailText + "；" + modeText));
        lastSolutions = {sol};
        canvas->scene({c1, c2, c3, {sol}, mode, lines, polygons});
        canvas->setSelected(0);
}

QString csvEscape(const QString& s)
{
    if (s.contains(',') || s.contains('"') || s.contains('\n') || s.contains('\r'))
    {
        QString t = s;
        t.replace('"', "\"\"");
        return '"' + t + '"';
    }
    return s;
}

void MainWindow::Csv()
{
    QString path = QFileDialog::getSaveFileName
        (this, "导出 CSV", "results.csv", "CSV 文件 (*.csv)");
    if (path.isEmpty())
        return;

    const DrawMode mode = modeAt(modeCombo->currentIndex());
    std::array<Polygon, 3> polygons;
    QString polygonError;
    if (!readPolygons(polygons, mode, polygonError))
    {
        statusBar()->showMessage(polygonError, 5000);
        return;
    }

    QFile file(path);
    if (!file.open(QIODevice::WriteOnly | QIODevice::Text))
    {
        statusBar()->showMessage("无法写入: " + path, 3000);
        return;
    }

    QTextStream out(&file);
    out.setEncoding(QStringConverter::Utf8);
    out << QChar(0xFEFF);
    out << "section,object,type,x,y,r,a,b,c\n";    //输出表头

    for (int i = 0; i < 3; ++i)
    {
        out << "known," << (i + 1) << ",";
        if (modeUsesLine(mode, i))
        {
            const Line line = readLine(i);
            out << "line,,,,"
                << QString::number(line.a, 'g', 12) << ","
                << QString::number(line.b, 'g', 12) << ","
                << QString::number(line.c, 'g', 12) << "\n";
        }
        else if (modeUsesPolygon(mode, i))
        {
            out << "polygon,,,,,,\n";
        }
        else
        {
            const Circle circle = readCircle(i);
            const bool targetRadius = mode == DrawMode::TTR && i == 2;
            out << (targetRadius ? "target-radius," : "circle,")
                << QString::number(circle.x, 'g', 12) << ","
                << QString::number(circle.y, 'g', 12) << ","
                << QString::number(circle.r, 'g', 12) << ",,,\n";
        }
    }

    for (int polygonSlot = 0; polygonSlot < 3; ++polygonSlot)
    {
        if (!modeUsesPolygon(mode, polygonSlot))
            continue;
        const Polygon& polygon = polygons[static_cast<size_t>(polygonSlot)];
        for (size_t i = 0; i < polygon.vertices.size(); ++i)
        {
            out << "polygon," << polygonCountForSlot(mode, polygonSlot) << ",vertex " << (i + 1) << ","
                << QString::number(polygon.vertices[i].x(), 'g', 12) << ","
                << QString::number(polygon.vertices[i].y(), 'g', 12) << ",,,,\n";
        }
    }
    out << "\n";

    int cols = table->columnCount();//导出表格内容
    for (int c = 0; c < cols; ++c)
    {
        if (c > 0) out << ",";
        QTableWidgetItem* h = table->horizontalHeaderItem(c);
        out << csvEscape(h ? h->text() : QString());
    }
    out << "\n";

    for (int r = 0; r < table->rowCount(); ++r)
    {
        for (int c = 0; c < cols; ++c)
        {
            if (c > 0) out << ",";
            QTableWidgetItem* item = table->item(r, c);
            out << csvEscape(item ? item->text() : QString());
        }
        out << "\n";
    }

    file.close();
    statusBar()->showMessage("已导出 CSV: " + path, 3000);
}

void MainWindow::Svg()
{
    QString path = QFileDialog::getSaveFileName(this, "导出 SVG", "tangent.svg", "SVG 文件 (*.svg)");
    if (path.isEmpty())
        return;

    QSvgGenerator gen;
    gen.setFileName(path);
    gen.setSize(QSize(800, 800));
    gen.setViewBox(QRect(0, 0, 800, 800));

    QPainter p(&gen);
    p.fillRect(QRect(0, 0, 800, 800), Qt::white);

    p.setPen(QPen(QColor(230, 230, 230), 1));
    for (int i = 0; i < 800; i += 50)
    {
        p.drawLine(i, 0, i, 800);
        p.drawLine(0, i, 800, i);
    }

    QSize oldSize = canvas->size();
    double oldZoom = canvas->zoom();
    QPointF oldPan  = canvas->pan();

    canvas->resetView();
    canvas->resize(800, 800);
    canvas->renderScene(&p);
    canvas->resize(oldSize);
    canvas->setView(oldZoom, oldPan);

    p.end();

    statusBar()->showMessage("已导出: " + path, 3000);
}

#ifdef ZZZ // 相切圆算法测试用的

#include <string>
#include <ctime>
#include <cstdio>
#include <cstring>
#include <cmath>
#include <vector>
#include <array>
#include <QMap>
using std::string;

class TSuit;
class TUnit
{
public:
    explicit TUnit(const string& name) : name(name) {}
    void begin();
    void end();
    void testCheck(bool bCheck, const char* msg = nullptr);

private:
    string name;
    int numOK = 0;
    int numAll = 0;
};

class TSuit
{
public:
    static TSuit* instance();
    void begin();
    void end();
    void addResult(int ok, int all)
    {
        numOK += ok;
        numAll += all;
        numUnit += 1;
    }
    int failed() const { return numAll - numOK; }
private:
    TSuit() = default;
    int numOK = 0;
    int numAll = 0;
    int numUnit = 0;
    clock_t start = 0;
};

#define TEST_SUIT_BEGIN  TSuit::instance()->begin()
#define TEST_SUIT_END TSuit::instance()->end()

#define TEST_UNIT_BEGIN(name) do { TUnit unit(name); unit.begin()
#define TEST_UNIT_END         unit.end(); } while (0)

#define TEST_CHECK(cond, msg) unit.testCheck((cond), (msg))
#define CHECK_Q(cond, msg)    unit.testCheck((cond), (msg))

string date_time()
{
    time_t rawtime;
    time(&rawtime);
    struct tm* timeinfo = localtime(&rawtime);
    char buffer[256] = {0};
    strftime(buffer, 256, "[%Y-%m-%d %H:%M:%S]", timeinfo);
    return string(buffer);
}

void printResult(bool bOK)
{
    printf(bOK ? "[   OK   ]" : "[ FAIL ]");
    printf(" ");
}

void TUnit::testCheck(bool bCheck, const char* msg)
{
    printResult(bCheck);
    printf("%s\n", (msg != nullptr) ? msg : " ");
    numOK += bCheck ? 1 : 0;
    numAll += 1;
}

void TUnit::begin()
{
    printf("[ %s ]\n-----------------------------------------------------\n", name.c_str());
}

void TUnit::end()
{
    printf("-----------------------------------------------------\n");
    printf("Total:%d, Success:%d, Failed:%d\n\n", numAll, numOK, numAll - numOK);
    TSuit::instance()->addResult(numOK, numAll);
}

TSuit* TSuit::instance()
{
    static TSuit suit;
    return &suit;
}

void TSuit::begin()
{
    numOK = 0; numAll = 0; numUnit = 0; start = clock();
    printf("Test Suit Begin %s\n-----------------------------------------------------\n\n", date_time().c_str());
}

void TSuit::end()
{
    printf("Test Suit End %s\n-----------------------------------------------------\n", date_time().c_str());
    printf("[Test Result] Unit:%d, Total:%d, Success:%d, Failed:%d, CostTime:%.2f s\n",
           numUnit, numAll, numOK, numAll - numOK, (clock() - start) / 1000.0f);
}

bool near(double a, double b, double eps = 1e-6) { return std::abs(a - b) < eps; }
void test_basic_geometry()
{
    TEST_UNIT_BEGIN("基础几何验证");

    Line validL{1, 1, 0};    // 测试直线
    Line invalidL{0, 0, 0};
    TEST_CHECK(validLine(validL) == true, "合法直线法向量非零");
    TEST_CHECK(validLine(invalidL) == false, "非法直线法向量为零");

    CHECK_Q(sideName(1, 0) == "右侧", "方位角 0度 右侧");
    CHECK_Q(sideName(0, 1) == "上侧", "方位角 90度 上侧");
    CHECK_Q(sideName(-1, 0) == "左侧", "方位角 180度 左侧");
    CHECK_Q(sideName(0, -1) == "下侧", "方位角 270度 下侧");
    CHECK_Q(sideName(1, 1) == "右上侧", "方位角 45度 右上侧");

    Circle c{0, 0, 5};    // 测试圆与直线的相切校验
    Line l1{1, 0, 0}; // x=0 穿过圆心
    Line l2{1, 0, 5}; // x=-5 与圆左侧相切
    Line l3{1, 0, 3}; // x=-3 相交

    TEST_CHECK(!tangent(c, l1), "圆与穿过圆心的直线不相切");
    TEST_CHECK(tangent(c, l2), "圆与 x=-5 相切");

    Circle c1{0, 0, 2};    //测试圆与圆的相切校验
    Circle c2{3, 0, 1}; // 外切 (d = 3 = 2+1)
    Circle c3{1, 0, 1}; // 内切 (d = 1 = 2-1)
    Circle c4{5, 0, 1}; // 相离 (d = 5 > 3)

    TEST_CHECK(tangent(c1, c2, 1), "圆外切校验sign=1");
    TEST_CHECK(tangent(c1, c3, -1), "圆内切校验sign=-1");
    TEST_CHECK(!tangent(c1, c4, 1), "圆相离不符合外切");

    TEST_UNIT_END;
}

void test_polygon_tangent()
{
    TEST_UNIT_BEGIN("多边形切线判定");

    Polygon square;
    square.vertices = { QPointF(0, 0), QPointF(4, 0), QPointF(4, 4), QPointF(0, 4) };

    Circle inner{ 2, 1, 1 };    //圆完全在内部，内切于底边y=0
    TEST_CHECK(polygonTangent(inner, square, 0, 1), "内部相切: 内切于底边");
    TEST_CHECK(!polygonTangent(inner, square, 1, 1), "内部相切: 不切于右边");

    Circle outer{ 5, 2, 1 }; //圆在外部，外切于右边x=4
    TEST_CHECK(polygonTangent(outer, square, 1, -1), "外部相切: 外切于右边");

    Circle corner{ 4.5, 4.5, 0.5 };  //切点超界
    TEST_CHECK(!polygonTangent(corner, square, 1, -1), "切点超出右上角边界: 必须返回false");

    Circle cross{ 2, 2, 2.5 };    //相交但不切
    TEST_CHECK(!polygonTangent(cross, square, 0, 1), "圆过大与多边形相交: 返回false");

    TEST_CHECK(!polygonTangent(inner, square, -1, 1), "边索引为-1越界: 返回false");
    TEST_CHECK(!polygonTangent(inner, square, 4, 1), "边索引为4越界: 返回false");

    TEST_UNIT_END;
}

void test_ttr()
{
    TEST_UNIT_BEGIN("两圆定半径相切");

//已知两圆外离
    Circle c1{0, 0, 1};
    Circle c2{6, 0, 2};

//半径刚好能卡在中间外切
//距离=6, r1=1, r2=2中间相切 r = (6 - 1 - 2) / 2 = 1.5
    std::vector<TangentCircle> res1 = solve_ttr(c1, c2, 1.5);
    TEST_CHECK(res1.size() == 1, "两圆外离定半径中间相切:应有 1 个解");
    std::vector<TangentCircle> res1b = solve_ttr(c1, c2, 1.6);
    TEST_CHECK(res1b.size() == 2, "两圆外离定半径略大:应有 2 个解");

//目标半径极大 包住两个圆
    std::vector<TangentCircle> res2 = solve_ttr(c1, c2, 10.0);
    TEST_CHECK(res2.size() > 0, "两圆外离大圆:有解");

//目标半径极小 无法同时接触两圆
    std::vector<TangentCircle> res3 = solve_ttr(c1, c2, 0.1);
    TEST_CHECK(res3.empty(), "两圆外离目标半径过小:无解");

    Circle c3{1, 0, 2}; //与 c1 相交
    std::vector<TangentCircle> res4 = solve_ttr(c1, c3, 0.5);
    TEST_CHECK(!res4.empty(), "两圆相交定半径:有解");

    TEST_UNIT_END;
}

void test_ttt()
{
    TEST_UNIT_BEGIN("三圆相切");

//两两相离
    Circle c1{0, 0, 1};
    Circle c2{5, 0, 1};
    Circle c3{2.5, 4.33, 1};
    const std::array<Line, 3> noLines{};
    const std::array<Polygon, 3> noPolygons{};
    std::vector<TangentCircle> res1 = solve_ttt(c1, c2, c3);
    const std::array<Circle, 3> circles1{c1, c2, c3};
    const MatchData match1{circles1, noLines, noPolygons, DrawMode::TTT};
    TEST_CHECK(!res1.empty(), "标准三圆求解: 成功");
    for (TangentCircle& sol : res1)
    {
        TEST_CHECK(solutionMatches(match1, sol), "标准三圆验证解");
    }

    Circle same1{0, 0, 2};
    Circle same2{0, 0, 2};
    std::vector<TangentCircle> res2 = solve_ttt(same1, same2, c3);
    TEST_CHECK(res2.empty(), "同心圆退化求解: 应该无解或跳过");

    Circle line1{0, 0, 1};
    Circle line2{2, 0, 1};
    Circle line3{4, 0, 1};
    const std::array<Circle, 3> circles2{line1, line2, line3};
    const MatchData match2{circles2, noLines, noPolygons, DrawMode::TTT};
    std::vector<TangentCircle> res3 = solve_ttt(line1, line2, line3);
    for (const TangentCircle& sol : res3)
    {
        TEST_CHECK(solutionMatches(match2, sol), "共线三圆: 返回解必须通过校验");
    }
    TEST_CHECK(res3.empty(), "共线三圆: 不应返回垃圾解");

    TEST_UNIT_END;
}

void test_linear_circle_combo()
{
    TEST_UNIT_BEGIN("混合相切求解");
    std::array<Circle, 3> circles = {Circle{4, 4, 1}, Circle{0, 0, 0}, Circle{0, 0, 0}};
    std::array<Line, 3> lines =
    {
        Line{1, 0, 0},
        Line{1, 0, 0},   // 直线1x=0
        Line{0, 1, 0}    // 直线2y=0
    };
    std::array<Polygon, 3> polygons;
    const MatchData matchData{circles, lines, polygons, DrawMode::TLL};

    SolveData solveData{circles[0], circles[1], circles[2], lines, DrawMode::TLL, polygons, {-1, -1, -1}};
    std::vector<TangentCircle> resTLL = solveMix(solveData);
    TEST_CHECK(!resTLL.empty(), "两线一圆: 求解成功");
    for (TangentCircle& s : resTLL)
    {
        TEST_CHECK(solutionMatches(matchData, s), "两线一圆: 通过校验");
    }

    lines[1] = {1, 0, 0};   // x=0
    lines[2] = {1, 0, -5};  // x=5
    circles[0] = {2.5, 2.5, 0.5};

    solveData.c1 = circles[0];
    solveData.lines = lines;

    std::vector<TangentCircle> resParallel = solveMix(solveData);
    TEST_CHECK(!resParallel.empty(), "平行线一圆: 求解成功");
    for (TangentCircle& s : resParallel)
    {
        TEST_CHECK(solutionMatches(matchData, s), "平行线一圆: 通过校验");
    }

    TEST_UNIT_END;
}

void test_dedup()
{
    TEST_UNIT_BEGIN("解去重");

    std::vector<TangentCircle> sols;

    sols.push_back({{1.0, 2.0, 3.0}, 1, 1, 1 });
    sols.push_back({{1.0, 2.0, 3.0}, 1, 1, 1 });

//1e-6精度内的极小误差
    sols.push_back({{1.0000001, 2.0000001, 3.0000001}, 1, 1, 1 });

//符号不同，但坐标一致有些相切方向不同，但圆重合
    sols.push_back({{1.0, 2.0, 3.0}, -1, -1, -1 });

//完全不同的解
    sols.push_back({{4.0, 5.0, 6.0}, 1, 1, 1 });

    std::vector<TangentCircle> result = dedupSolutions(sols);
    TEST_CHECK(result.size() == 2, "四个输入，去重后应剩余2个独立解");

    if (result.size() == 2)
    {
        TEST_CHECK(near(result[0].c.x, 1.0) && near(result[1].c.x, 4.0), "去重后的坐标结果正确");
    }

    TEST_UNIT_END;
}

void test_polygon_validation()
{
    TEST_UNIT_BEGIN("多边形合法性校验");

    Polygon p;

    p.vertices = { QPointF(0, 0), QPointF(2, 0), QPointF(2, 2), QPointF(0, 2) };
    double twiceArea = 0;
    for (size_t i = 0; i < p.vertices.size(); ++i)
    {
        const QPointF& c = p.vertices[i];
        const QPointF& n = p.vertices[(i + 1) % p.vertices.size()];
        twiceArea += c.x() * n.y() - n.x() * c.y();
    }
    TEST_CHECK(std::abs(twiceArea) > 1e-9, "正方形面积大于0");

    p.vertices = { QPointF(0, 0), QPointF(4, 0), QPointF(2, 2), QPointF(4, 4), QPointF(0, 4) };
    int orientation = 0;
    bool isConvex = true;
    for (size_t i = 0; i < p.vertices.size(); ++i)
    {
        const QPointF& a = p.vertices[i];
        const QPointF& b = p.vertices[(i + 1) % p.vertices.size()];
        const QPointF& c = p.vertices[(i + 2) % p.vertices.size()];
        double cross = (b.x() - a.x()) * (c.y() - b.y()) - (b.y() - a.y()) * (c.x() - b.x());
        int currOri = cross > 0 ? 1 : -1;
        if (orientation != 0 && currOri != orientation)
        {
            isConvex = false;
            break;
        }
        orientation = currOri;
    }
    TEST_CHECK(isConvex == false, "凹多边形能被检测出不是凸多边形");

    p.vertices = { QPointF(0, 0), QPointF(0, 0), QPointF(0, 0) };
    twiceArea = 0;
    for (size_t i = 0; i < p.vertices.size(); ++i)
    {
        const QPointF& c = p.vertices[i];
        const QPointF& n = p.vertices[(i + 1) % p.vertices.size()];
        twiceArea += c.x() * n.y() - n.x() * c.y();
    }
    TEST_CHECK(std::abs(twiceArea) < 1e-9, "退化多边形面积为0");

    TEST_UNIT_END;
}

void test_external_verification()
{
    TEST_UNIT_BEGIN("外部解验证模拟");

    std::array<Circle, 3> circles = { Circle{0, 0, 2}, Circle{10, 0, 2}, Circle{5, 8, 2} };
    std::array<Line, 3> lines = {};
    std::array<Polygon, 3> polygons = {};

    Circle extSol{5, 3, 2};
    TangentCircle sol{extSol, 1, 1, 1};

    const MatchData matchData{circles, lines, polygons, DrawMode::TTT};
    bool ok = solutionMatches(matchData, sol);
    TEST_CHECK(ok == false, "未相切的解：验证结果应为 false");

    int s1 = circleSign(extSol, circles[0]);
    TEST_CHECK(s1 == 1 || s1 == -1, "符号猜测逻辑：返回合法符号");

    TEST_UNIT_END;
}

void test_mode_helpers()
{
    TEST_UNIT_BEGIN("模式辅助函数");

    TEST_CHECK(modeUsesLine(DrawMode::TTT, 0) == false, "TTT: 无直线");
    TEST_CHECK(modeUsesPolygon(DrawMode::TTT, 0) == false, "TTT: 无多边形");

    TEST_CHECK(modeUsesLine(DrawMode::LLL, 0) == true, "LLL: 有直线");

    TEST_CHECK(modeUsesPolygon(DrawMode::TTP, 2) == true, "TTP: 槽位2是多边形");

    TEST_CHECK(modeUsesCircle(DrawMode::CPP, 0) == true, "CPP: 槽位0是圆");
    TEST_CHECK(modeUsesPolygon(DrawMode::CPP, 1) == true, "CPP: 槽位1是多边形");

    TEST_CHECK(modeUsesLine(DrawMode::LPP, 0) == true, "LPP: 槽位0是线");
    TEST_CHECK(modeUsesPolygon(DrawMode::LPP, 1) == true, "LPP: 槽位1是多边形");

    TEST_CHECK(modeAt(0) == DrawMode::TTT, "Index 0 TTT");
    TEST_CHECK(modeAt(2) == DrawMode::LLL, "Index 2 LLL");
    TEST_CHECK(modeAt(10) == DrawMode::PPP, "Index 10 PPP");

    TEST_UNIT_END;
}

void test_stress()
{
    TEST_UNIT_BEGIN("求解器测试");

    std::array<Circle, 3> circles = { Circle{0,0,0}, Circle{0,0,0}, Circle{0,0,0} };
    std::array<Line, 3> lines = { Line{1,0,0}, Line{0,1,0}, Line{1,1,-5} };
    std::array<Polygon, 3> polygons;

    int totalSols = 0;
    bool allValid = true;
    for (int i = 0; i < 10; ++i)
    {
        SolveData solveData{circles[0], circles[1], circles[2], lines, DrawMode::LLL,polygons, {-1, -1, -1}};
        std::vector<TangentCircle> res = solveMix(solveData);
        totalSols += res.size();
        for (const TangentCircle& sol : res)
        {
            const MatchData matchData{circles, lines, polygons, DrawMode::LLL};
            if (!solutionMatches(matchData, sol))
            {
                allValid = false;
                break;
            }
        }
        if (!allValid)
            break;
    }
    TEST_CHECK(allValid,"多次迭代求解返回的解全部通过校验");
    TEST_CHECK(totalSols > 0,"LLL 模式应至少返回一个解");
    TEST_UNIT_END;
}

void test_grid_step()
{
    TEST_UNIT_BEGIN("网格步长 niceGridStep");

    TEST_CHECK(near(niceGridStep(0.5), 1.0), "极小步长取整为 1");
    TEST_CHECK(near(niceGridStep(1.0), 1.0), "步长 1 保持 1");
    TEST_CHECK(near(niceGridStep(1.2), 2.0), "步长 1.2 取整为 2");
    TEST_CHECK(near(niceGridStep(3.0), 5.0), "步长 3 取整为 5");
    TEST_CHECK(near(niceGridStep(7.0), 10.0), "步长 7 取整为 10");
    TEST_CHECK(near(niceGridStep(12.0), 20.0), "步长 12 取整为 20");
    TEST_CHECK(near(niceGridStep(60.0), 100.0), "步长 60 取整为 100");
    TEST_CHECK(near(niceGridStep(1e-3), 1.0), "非法小值兜底为 1");
    TEST_CHECK(near(niceGridStep(std::numeric_limits<double>::infinity()), 1.0),"无穷大步长兜底为 1.0");

    for (double v = 0.1; v < 1000.0; v *= 1.37)
    {
        const double step = niceGridStep(v);
        TEST_CHECK(std::isfinite(step) && step >= 1.0, "随机步长取整结果有效");
    }

    TEST_UNIT_END;
}

void test_measurements()
{
    TEST_UNIT_BEGIN("面积周长测量 measure");

    Circle c{0, 0, 1};
    TEST_CHECK(near(c.area(), std::acos(-1.0), 1e-9), "单位圆面积 = pi");
    TEST_CHECK(near(c.perimeter(), 2.0 * std::acos(-1.0), 1e-9), "单位圆周长 = 2pi");

    Polygon square;
    square.vertices = {QPointF(0, 0), QPointF(3, 0), QPointF(3, 4), QPointF(0, 4)};
    TEST_CHECK(near(square.area(), 12.0), "3x4 矩形面积 = 12");
    TEST_CHECK(near(square.perimeter(), 14.0), "3x4 矩形周长 = 14");

    Polygon tri;
    tri.vertices = {QPointF(0, 0), QPointF(4, 0), QPointF(0, 3)};
    TEST_CHECK(near(tri.area(), 6.0), "直角三角形面积 = 6");
    TEST_CHECK(near(tri.perimeter(), 12.0), "直角三角形周长 = 12");

    Polygon empty;
    TEST_CHECK(near(empty.area(), 0.0) && near(empty.perimeter(), 0.0),"空多边形测量为 0");

    Polygon two;
    two.vertices = {QPointF(0, 0), QPointF(1, 0)};
    TEST_CHECK(near(two.area(), 0.0) && near(two.perimeter(), 0.0), "少于三个顶点的多边形测量为 0");

    TEST_UNIT_END;
}

void test_side_name_all_directions()
{
    TEST_UNIT_BEGIN("方位角命名");

    const double d45 = std::sqrt(2.0) / 2.0;
    CHECK_Q(sideName(d45, d45) == "右上侧", "45度 右上侧");
    CHECK_Q(sideName(-d45, d45) == "左上侧", "135度 左上侧");
    CHECK_Q(sideName(-d45, -d45) == "左下侧", "225度 左下侧");
    CHECK_Q(sideName(d45, -d45) == "右下侧", "315度 右下侧");
    CHECK_Q(sideName(1.0, 0.2) == "右侧", "约 11度 右侧");
    CHECK_Q(sideName(0.2, 1.0) == "上侧", "约 79度 上侧");
    CHECK_Q(sideName(-1.0, -0.2) == "左侧", "约 191度 左侧");
    CHECK_Q(sideName(-0.2, -1.0) == "下侧", "约 259度 下侧");
    CHECK_Q(sideName(std::cos(22.5 * M_PI / 180.0), std::sin(22.5 * M_PI / 180.0)) == "右上侧","22.5 度边界归右上侧");

    TEST_UNIT_END;
}

void test_csv_escape_unit()
{
    TEST_UNIT_BEGIN("CSV 转义 csvEscape");

    CHECK_Q(csvEscape("abc") == "abc", "普通文本不需要转义");
    CHECK_Q(csvEscape("a,b") == "\"a,b\"", "含逗号需要加引号");
    CHECK_Q(csvEscape("a\"b") == "\"a\"\"b\"", "含引号需要双写");
    CHECK_Q(csvEscape("a\nb") == "\"a\nb\"", "含换行需要加引号");
    CHECK_Q(csvEscape("a\rb") == "\"a\rb\"", "含回车需要加引号");
    CHECK_Q(csvEscape(QString()) == QString(), "空字符串保持空");
    CHECK_Q(csvEscape(",\"\n\r") == "\",\"\"\n\r\"", "全部特殊字符叠加转义");

    TEST_UNIT_END;
}

void test_tangent_circle_struct()
{
    TEST_UNIT_BEGIN("TangentCircle 结构行为");

    TangentCircle a{ {1.0, 2.0, 3.0}, 1, -1, 1 };
    TEST_CHECK(a.s1 == 1 && a.s2 == -1 && a.s3 == 1, "符号成员初始化正确");
    TEST_CHECK(a.e1 == -1 && a.e2 == -1 && a.e3 == -1, "边索引默认 -1");

    TangentCircle b = a;
    TEST_CHECK(b.c.x == a.c.x && b.s1 == a.s1, "结构可拷贝");

    std::vector<TangentCircle> vec(10, a);
    TEST_CHECK(vec.size() == 10, "结构可放入容器批量构造");

    vec.push_back(TangentCircle{ {9.0, 9.0, 9.0}, -1, -1, -1 });
    TEST_CHECK(vec.back().s3 == -1, "尾部插入新元素");

    TEST_UNIT_END;
}

void test_line_canonical()
{
    TEST_UNIT_BEGIN("直线规范表示");

    Line horizontal{0, 1, -2};   // y = 2
    Circle c1{0, 3, 1};           // 圆心到 y=2 的距离等于半径
    Circle c2{0, 2, 3};           // 跨过直线
    TEST_CHECK(tangent(c1, horizontal), "圆与水平直线相切");
    TEST_CHECK(!tangent(c2, horizontal), "跨过直线的圆不相切");

    Line vertical{1, 0, 4};      // x = -4
    Circle c3{-6, 0, 2};
    TEST_CHECK(tangent(c3, vertical),"垂直直线相切判定");

    Line diag{std::sqrt(0.5),std::sqrt(0.5),0};
    Circle c4{std::sqrt(2.0),std::sqrt(2.0),2.0};
    TEST_CHECK(tangent(c4, diag),"单位法向量直线相切判定");

    TEST_UNIT_END;
}

void test_dedup_tolerance()
{
    TEST_UNIT_BEGIN("去重容差边界");

    std::vector<TangentCircle>same;
    same.push_back({{0,0,1},1,1,1});
    same.push_back({{0,0,1},1,1,1});
    same.push_back({{0,0,1},1,1,1});
    same.push_back({{0,0,1},1,1,1});
    TEST_CHECK(dedupSolutions(same).size() == 1,"完全相同的解去重为 1");

    std::vector<TangentCircle>distinct;
    for (int i = 0; i < 5; ++i)
        distinct.push_back({{i * 10.0, 0, 1}, 1, 1, 1});
    TEST_CHECK(dedupSolutions(distinct).size() == 5,"互不相同的解全部保留");

    std::vector<TangentCircle>nearDup;
    nearDup.push_back({{0, 0, 1}, 1, 1, 1});
    nearDup.push_back({{4e-7, 0, 1}, 1, 1, 1});
    TEST_CHECK(dedupSolutions(nearDup).size() == 1,"4e-7 误差四舍五入去重");

    std::vector<TangentCircle>far;
    far.push_back({{0, 0, 1}, 1, 1, 1});
    far.push_back({{2e-6, 0, 1}, 1, 1, 1});
    TEST_CHECK(dedupSolutions(far).size() == 2,"2e-6 误差为不同解");

    TEST_UNIT_END;
}

void test_reference_dataset()
{
    TEST_UNIT_BEGIN("参考配置数据集");

    struct RefCase {const char* name; Circle a, b, cc; int minSols;};
    const RefCase cases[] =
        {
          {"外离三圆",  {0, 0, 1}, {6, 0, 1},  {3, 5, 1},   2},
          {"外切两圆",  {0, 0, 1}, {2, 0, 1},  {1, 3, 0.5}, 1},
          {"大小悬殊",  {0, 0, 5}, {20, 0, 1}, {0, 20, 1},  2},
          {"近共线",    {0, 0, 1}, {3, 0, 1},  {6, 0.01, 1}, 0},
          {"内含两圆",  {0, 0, 5}, {0, 0, 2},  {1, 0, 0.5}, 0},
          };

    for (const RefCase& rc : cases)
    {
        std::vector<TangentCircle> sols = solve_ttt(rc.a, rc.b, rc.cc);
        TEST_CHECK(static_cast<int>(sols.size()) >= rc.minSols, rc.name);
        for (const TangentCircle& s : sols)
        {
            TEST_CHECK(s.c.r > 0, "参考配置解半径为正");
        }
    }

    TEST_UNIT_END;
}

void test_ttr_contract()
{
    TEST_UNIT_BEGIN("两圆定半径求解约束");

    const Circle pairs[][2] =
        {
          {{0, 0, 1}, {6, 0, 2}},
          {{0, 0, 3}, {4, 0, 2}},
          {{1, 1, 1}, {5, 5, 1}},
          {{0, 0, 5}, {1, 0, 1}},
          };

    for (int i = 0; i < 4; ++i)
    {
        const std::vector<TangentCircle> solutions = solve_ttr(pairs[i][0], pairs[i][1], 2.0);
        for (const TangentCircle& solution : solutions)
        {
            TEST_CHECK(near(solution.c.r, 2.0), "解半径等于目标半径");
            TEST_CHECK(tangent(solution.c, pairs[i][0], solution.s1)&&tangent(solution.c, pairs[i][1], solution.s2),"返回解与两个已知圆满足相切关系");
        }
    }

    TEST_CHECK(solve_ttr({0, 0, 1},{6, 0, 2},0.0).empty(),"零半径输入无解");
    TEST_CHECK(solve_ttr({0, 0, 1},{6, 0, 2},-1.0).empty(),"负半径输入无解");

    TEST_UNIT_END;
}

void test_misc_geometry()
{
    TEST_UNIT_BEGIN("几何工具");

    TEST_CHECK(validLine({0, 0, 0}) == false,"零法向量直线非法");
    TEST_CHECK(validLine({0.6, 0.8, 0}) == true,"法向量长度大于0.5的直线合法");
    TEST_CHECK(validLine({-1, 0, 5}) == true,"负分量直线合法");

    const Polygon square{{QPointF(0, 0), QPointF(4, 0), QPointF(4, 4), QPointF(0, 4)}};
    const Line edge = polygonEdgeLine(square, 0);
    TEST_CHECK(near(edge.a, 0.0) && near(edge.b, 1.0),"底边法向量朝上");
    TEST_CHECK(near(edge.c, 0.0), "底边过原点");

    const Line right = polygonEdgeLine(square, 1);
    TEST_CHECK(near(right.a, -1.0) && near(right.b, 0.0),"右边法线朝内");
    TEST_CHECK(near(right.c, 4.0),"右边 x=4");

    TEST_CHECK(polygonCountForSlot(DrawMode::PPP,2) == 3,"PPP 槽位2 是第3个多边形");
    TEST_CHECK(lineNumberForSlot(DrawMode::LLL,2) == 3,"LLL 槽位2 是第3条直线");
    TEST_CHECK(polygonEdgeForSlot({{0, 0, 1}, 1, 1, 1, 7, 8, 9},1) == 8,"边索引读取槽位1");

    TEST_UNIT_END;
}

namespace archive_utils
{
struct SolutionStats
{
    double minR = 0, maxR = 0, avgR = 0;
    double minX = 0, maxX = 0;
    double minY = 0, maxY = 0;
    int count = 0;
};

SolutionStats summarize(const std::vector<TangentCircle>& sols)
{
    SolutionStats s;
    s.count = static_cast<int>(sols.size());
    if (sols.empty())
        return s;
    s.minR = s.maxR = s.avgR = sols.front().c.r;
    s.minX = s.maxX = sols.front().c.x;
    s.minY = s.maxY = sols.front().c.y;
    double sumR = 0;
    for (const TangentCircle& sol : sols)
    {
        s.minR = std::min(s.minR, sol.c.r);
        s.maxR = std::max(s.maxR, sol.c.r);
        s.minX = std::min(s.minX, sol.c.x);
        s.maxX = std::max(s.maxX, sol.c.x);
        s.minY = std::min(s.minY, sol.c.y);
        s.maxY = std::max(s.maxY, sol.c.y);
        sumR += sol.c.r;
    }
    s.avgR = sumR / sols.size();
    return s;
}

QString describeSolution(const TangentCircle& sol, int index)
{
    return QString("#%1 (x=%2, y=%3, r=%4, s=%5%6%7)")
    .arg(index).arg(sol.c.x, 0, 'f', 4).arg(sol.c.y, 0, 'f', 4).arg(sol.c.r, 0, 'f', 4)
    .arg(sol.s1).arg(sol.s2).arg(sol.s3);
}
struct TraceLog
{
    QStringList entries;
    void add(const QString& message)
    {
        entries.append(QString("[%1] %2").arg(entries.size()).arg(message));
    }
    int size() const {return entries.size();}
    QString last() const {return entries.isEmpty() ? QString() : entries.last();}
};

QString buildTextReport(const std::vector<TangentCircle>& sols)
{
    const SolutionStats st = summarize(sols);
    QString out;
    out += QString("解数量: %1\n").arg(st.count);
    out += QString("R 范围: [%1, %2] 平均 %3\n").arg(st.minR, 0, 'f', 4).arg(st.maxR, 0, 'f', 4).arg(st.avgR, 0, 'f', 4);
    out += QString("X 范围: [%1, %2]\n").arg(st.minX, 0, 'f', 4).arg(st.maxX, 0, 'f', 4);
    out += QString("Y 范围: [%1, %2]\n").arg(st.minY, 0, 'f', 4).arg(st.maxY, 0, 'f', 4);
    return out;
}
struct LabelCounter
{
    QMap<QString, int> counts;
    void bump(const QString& label)
    {
        counts[label] += 1;
    }
    int total() const
    {
        int n = 0;
        for (QMap<QString, int>::const_iterator it = counts.begin(); it != counts.end(); ++it)
            n += it.value();
        return n;
    }
};
} // namespace archive_utils

void test_archive_utils()
{
    TEST_UNIT_BEGIN("存档工具自测");

    std::vector<TangentCircle> sample =
        {
          {{0, 0, 1},1,1,1},
          {{5, 0, 2},1,-1,1},
          {{-3, 4, 0.5},-1,1,-1},
          };

    const archive_utils::SolutionStats st = archive_utils::summarize(sample);
    TEST_CHECK(st.count == 3,"统计数量正确");
    TEST_CHECK(near(st.minR,0.5) && near(st.maxR,2.0),"R 范围正确");
    TEST_CHECK(near(st.avgR,(1.0 + 2.0 + 0.5)/3.0),"R 均值正确");

    CHECK_Q(archive_utils::describeSolution(sample[0], 0).startsWith("#0"),"描述串以序号开头");

    archive_utils::TraceLog log;
    log.add("begin");
    log.add("solve");
    log.add("end");
    TEST_CHECK(log.size() == 3,"日志条数正确");
    CHECK_Q(log.last() == "[2] end","日志正确");

    CHECK_Q(archive_utils::buildTextReport(sample).contains("解数量: 3"),"报告包含数量行");

    archive_utils::LabelCounter counter;
    counter.bump("a");
    counter.bump("a");
    counter.bump("b");
    TEST_CHECK(counter.total() == 3,"计数器总数正确");

    TEST_UNIT_END;
}

int tests()
{
    TEST_SUIT_BEGIN;

    test_basic_geometry();
    test_polygon_tangent();
    test_ttr();
    test_ttt();
    test_linear_circle_combo();
    test_dedup();
    test_polygon_validation();
    test_external_verification();
    test_mode_helpers();
    test_stress();
    test_grid_step();
    test_measurements();
    test_side_name_all_directions();
    test_csv_escape_unit();
    test_tangent_circle_struct();
    test_line_canonical();
    test_dedup_tolerance();
    test_reference_dataset();
    test_ttr_contract();
    test_misc_geometry();
    test_archive_utils();

    TEST_SUIT_END;
    return TSuit::instance()->failed();
}

#endif // ZZZ