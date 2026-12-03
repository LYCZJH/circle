#include "mainwindow.h"
#include <QApplication>

#ifdef ZZZ
int tests();
#endif

int main(int argc, char *argv[])
{
    QApplication a(argc, argv);
#ifdef ZZZ
    return tests();
#endif
    MainWindow w;
    w.show();
    return QApplication::exec();
}