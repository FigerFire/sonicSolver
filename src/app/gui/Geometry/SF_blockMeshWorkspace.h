/// @file
/// @brief 编辑结构块、边界面和网格划分，并读写对应的网格字典。
///
/// @par 接口约定
/// 编辑页面读取当前项目文档和选择。对几何定义的修改需经项目编辑入口提交；视口选择和高亮本身不改变求解网格。

#pragma once
#include "SF_project.h"
#include <QWidget>
class QPlainTextEdit;
class QLabel;
class QTableWidget;
class QSpinBox;
class QTreeWidget;
class QTreeWidgetItem;
class QFileSystemWatcher;
namespace SF::GUI {
/// @brief Geometry/Mesh 的共享声明编辑器；布种修改只写 cells/grading。
class BlockMeshWorkspace : public QWidget {
    Q_OBJECT
public:
    explicit BlockMeshWorkspace(QWidget* parent=nullptr);
    void setDocuments(const QVector<ConfigDocument>& documents);
    void setMeshMode(bool mesh);
signals:
    void exteriorFaceSelected(int block, int side);
    void seedAxisSelected(int block, int axis);
    void operationRecorded(const QString& command, const QStringList& arguments);
    void documentEdited(int document,int entry,const QString& text);
private:
    void applyDictionary();
    void populatePatches(const QString& path);
    void editPatch(QTreeWidgetItem* item);
    void readWatchedFile();
    int document_=-1;
    QString generation_,watched_,source_;
    QPlainTextEdit* dictionary_;
    QTableWidget* blocks_;
    QSpinBox* ghostLayers_;
    QWidget* ghostRow_;
    QTreeWidget* patches_;
    QLabel* status_;
    QFileSystemWatcher* watcher_;
};
}
