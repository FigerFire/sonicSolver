/// @file
/// @brief 保留原生 YAML 文本及其可编辑条目，供 GUI 读取和保存。
///
/// @par 接口约定
/// 编辑内存中的文档与保存算例是分开的操作。文件路径归项目管理，调用者应检查打开或保存返回的错误。

#pragma once
#include <QByteArray>
#include <QString>
#include <QVector>
namespace SF::GUI {
/// @brief 原生文档文本项；复杂 WHAT/HOW 由同一 YAML 文档编辑，不建立 GUI 数学副本。
struct ConfigEntry {
    QString section,sectionLabel,key,value;
};
class ConfigDocument {
public:
    bool load(const QString& path,QString* error=nullptr);
    bool setValue(int entry,const QString& text,QString* error=nullptr);
    const QString& path() const {return path_;}
    QString fileName() const;
    const QVector<ConfigEntry>& entries() const {return entries_;}
    bool dirty() const {return dirty_;}
    const QByteArray& originalBytes() const { return originalBytes_; }
private:
    QByteArray originalBytes_;
    QString path_;QVector<ConfigEntry> entries_;bool dirty_=false;
};
}
