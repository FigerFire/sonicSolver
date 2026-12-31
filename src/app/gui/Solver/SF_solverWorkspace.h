/// @file
/// @brief 编辑四轴文档并显示编译得到的方程与执行图。
///
/// @par 接口约定
/// 工作区从控制器接收文档或编译快照，以 Qt 信号报告编辑或操作请求。页面持有的显示对象不能作为运行时方程数据使用。

#pragma once
#include "SF_workspacePage.h"
#pragma push_macro("slots")
#undef slots
#include "app/application/SF_inspection.h"
#pragma pop_macro("slots")
#include <QWidget>
class QComboBox;
class QWebEngineView;
class QListWidget;
class QTextBrowser;
class QPlainTextEdit;
class QPushButton;
class QGraphicsScene;
class QGraphicsView;
namespace SF::GUI {
/// @brief 四轴编辑工作区；只借用编译快照，保存仍经 Controller 的原生事务。
class SolverWorkspace : public WorkspacePage {
    Q_OBJECT
public:
    explicit SolverWorkspace(QWidget* parent=nullptr);
    bool showsModule(const ProjectModule&, const ConfigEntry* header) const override;
    bool editDocument(int document, int entry, const ConfigDocument&) override;
    void setDocuments(const QVector<ConfigDocument>& documents) override;
    void setInspection(const ::SF::Application::CaseInspection& inspection) override;
    void setLocked(bool locked) override;
private:
    void refresh();
    void selectDocument();
    void refreshGraph();
    void connectBefore();
    System::ExecutionScope how_;
    QGraphicsView* graph_;
    QPushButton* connect_;
    QVector<ConfigDocument> documents_;
    std::vector<System::Equation> equations_;
    QString explanation_,stateText_;
    QWebEngineView* mathView_;
    QPlainTextEdit* latex_;
    QPushButton* applyLatex_;
    QComboBox *axis_,*document_;
    QListWidget* equationsList_;
    QTextBrowser* formula_;
    QPlainTextEdit* editor_;
    QPushButton* save_;
    bool locked_=true;
};
}
