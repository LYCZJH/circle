#pragma once
#include <QMainWindow>
#include <QWidget>
#include <QPointF>
#include <QString>
#include <QPainter>
#include <QLineF>
#include <array>
#include <cmath>
#include <vector>
#include <algorithm>

class QWheelEvent;
class QMouseEvent;
class QPaintEvent;
class QEvent;
class QDoubleSpinBox;
class QTableWidget;
class QPushButton;
class QGroupBox;
class QComboBox;
class QStackedWidget;
class QSpinBox;
class VertexEditor;
class QLabel;
class MainWindow;

struct Circle
{
    double x = 0, y = 0, r = 1;
    double area() const;
    double perimeter() const;
    double power() const
    {
        return x * x + y * y - r * r;
    }
};

struct Line
{
    double a = 0, b = 0, c = 0;
};

struct Polygon
{
    std::vector<QPointF> vertices;
    double area() const;
    double perimeter() const;
};

struct TangentCircle
{
    Circle c;
    int s1 = 1, s2 = 1, s3 = 1;
    int e1 = -1, e2 = -1, e3 = -1;
};

enum class DrawMode
{
    TTT, TTR, LLL, TLL, TTL,TTP, LLP, TLP, CPP, LPP, PPP
};

struct SceneData
{
    Circle c1;
    Circle c2;
    Circle c3;
    std::vector<TangentCircle> solutions;
    DrawMode mode;
    std::array<Line, 3> lines;
    std::array<Polygon, 3> polygons;
};

inline bool tangent(const Circle& sol, const Circle& known, int s, double eps = 1e-6)
{
    double d = std::hypot(sol.x - known.x, sol.y - known.y);
    double expected = (s > 0) ? (sol.r + known.r) : std::abs(sol.r - known.r);
    double scale = std::max(1.0, std::max({sol.r, known.r, d}));
    return std::abs(d - expected) < eps * scale;
}

inline bool solution(const Circle& c1, const Circle& c2, const Circle& c3, const TangentCircle& sol, double eps = 1e-6)
{
    return tangent(sol.c, c1, sol.s1, eps)&& tangent(sol.c, c2, sol.s2, eps)&& tangent(sol.c, c3, sol.s3, eps);
}

inline bool tangent(const Circle& sol, const Line& line, double eps = 1e-6)
{
    const double distance = std::abs(line.a * sol.x + line.b * sol.y + line.c);
    const double scale = std::max(1.0, std::max(sol.r, distance));
    return std::abs(distance - sol.r) < eps * scale;
}

class CanvasWidget : public QWidget
{
    Q_OBJECT

public:
    explicit CanvasWidget(QWidget* parent = nullptr);
    void scene(const SceneData& data);
    void setKnownCircles(const std::array<Circle, 3>& circles);
    void setPolygons(const std::array<Polygon, 3>& polygons);
    void renderScene(QPainter* p) const;

    void resetView();
    double zoom() const { return m_zoom; }
    QPointF pan() const { return m_pan; }
    void setView(double zoom, const QPointF& pan);
    void setSelected(int index);
    bool remove(int index);

signals:
    void hoverInfoChanged(const QString& text);

protected:
    void paintEvent(QPaintEvent*) override;
    void wheelEvent(QWheelEvent*) override;
    void mousePressEvent(QMouseEvent*) override;
    void mouseMoveEvent(QMouseEvent*) override;
    void mouseReleaseEvent(QMouseEvent*) override;
    void mouseDoubleClickEvent(QMouseEvent*) override;
    void leaveEvent(QEvent*) override;

private:
    Circle m_c1{0,0,1}, m_c2{4,0,1}, m_c3{2,3,1};
    std::array<Line, 3> m_lines{};
    std::array<Polygon, 3> m_polygons;
    std::vector<TangentCircle> m_sols;
    QRectF worldBounds() const;
    QRectF viewRect() const;
    double viewScale() const;
    QPointF worldToScreen(const QPointF& point) const;
    QPointF screenToWorld(const QPointF& point) const;
    QString hoverInfo(const QPointF& screenPoint) const;
    void drawGrid(QPainter* p, const QRectF& view) const;
    void drawEntities(QPainter* p, const QRectF& view) const;
    DrawMode m_mode = DrawMode::TTT;
    double  m_zoom = 1.0;
    QPointF m_pan{0, 0};
    bool    m_dragging = false;
    int     selSol = -1;
    QPoint  m_lastMousePos;
};

class MainWindow : public QMainWindow
{
    Q_OBJECT
public:
    explicit MainWindow(QWidget* parent = nullptr);

private slots:
    void onSolve();
    void Svg();
    void Csv();
    void onVerify();
    void onMode(int index);
    void onDelete();
    void onCircle(double value);
    void onPolygonSide(int count);
    void onPolygonVertex(double value);
    void onTable(int currentRow, int currentColumn, int previousRow, int previousColumn);
    void onCanvasHover(const QString& text);
    void onLine(double value);
private:
    friend class VertexEditor;
    void buildUi();
    Circle readCircle(int index) const;
    Line readLine(int index) const;
    bool readPolygon(int slot, Polygon& polygon, QString& error) const;
    bool readPolygons(std::array<Polygon, 3>& polygons, DrawMode mode, QString& error) const;
    void updateCircle(int index);
    void updatePolygon(int slot);
    void fillTable(const std::vector<TangentCircle>& sols, DrawMode mode, const std::array<Polygon, 3>& polygons);

    QDoubleSpinBox* inputs[3][3] = {};
    QLabel* circleMeasurements[3] = {};
    QDoubleSpinBox* lineInputs[3][4];
    QStackedWidget* entityEditors[3];
    QSpinBox* polygonSide[3];
    VertexEditor* polygonEditors[3] = {};
    QLabel* polygonVertices[3] = {};
    QDoubleSpinBox* extX;
    QDoubleSpinBox* extY;
    QDoubleSpinBox* extR;

    QTableWidget* table = nullptr;
    CanvasWidget* canvas = nullptr;
    std::vector<TangentCircle> lastSolutions;

    void updateInputsUi();
    QGroupBox* groupBoxes[3];
    QComboBox* modeCombo = nullptr;
    QPushButton* verifyBtn = nullptr;
};