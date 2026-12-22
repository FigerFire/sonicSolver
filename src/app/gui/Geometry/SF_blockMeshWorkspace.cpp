/// @file
/// @brief 编辑结构块、边界面和网格划分，并读写对应的网格字典。

#include "SF_blockMeshWorkspace.h"
#include "SF_blockMesh.h"
#include "infrastructure/io/mesh/SF_meshParameters.h"
#include "infrastructure/mesh/createMesh/SF_blockFaces.h"
#include <QComboBox>
#include <QDialog>
#include <QDialogButtonBox>
#include <QFormLayout>
#include <QLineEdit>
#include <QRegularExpression>
#include <QTreeWidget>
#include <QVBoxLayout>
#include <QHBoxLayout>
#include <QPushButton>
#include <QPlainTextEdit>
#include <QTableWidget>
#include <QHeaderView>
#include <QLabel>
#include <QFileDialog>
#include <QFile>
#include <QSaveFile>
#include <QFileSystemWatcher>
#include <QSignalBlocker>
#include <QSpinBox>
#include <limits>
#include <QTimer>
#include <yaml-cpp/yaml.h>
#include <cmath>
namespace SF::GUI {
namespace {
constexpr int FaceVerticesRole = Qt::UserRole;
constexpr int BlockIndexRole = Qt::UserRole + 1;
constexpr int BlockSideRole = Qt::UserRole + 2;
}

BlockMeshWorkspace::BlockMeshWorkspace(QWidget* parent):QWidget(parent){
    auto* layout=new QVBoxLayout(this);layout->setContentsMargins(0,0,0,0);
    patches_ = new QTreeWidget(this);
    patches_->setHeaderLabels({QStringLiteral("Body / 外露面"), QStringLiteral("Patch"), QStringLiteral("类型")});
    patches_->header()->setSectionResizeMode(0, QHeaderView::ResizeToContents);
    patches_->header()->setSectionResizeMode(1, QHeaderView::Stretch);
    layout->addWidget(patches_, 1);
    connect(patches_, &QTreeWidget::itemDoubleClicked, this, &BlockMeshWorkspace::editPatch);

    auto* advanced = new QPushButton(QStringLiteral("blockMeshDict"), this);
    advanced->setCheckable(true);
    layout->addWidget(advanced);
    auto* panel = new QWidget(this);
    auto* panelLayout = new QVBoxLayout(panel);
    panelLayout->setContentsMargins(0, 0, 0, 0);
    panel->hide();
    layout->addWidget(panel);
    connect(advanced, &QPushButton::toggled, panel, &QWidget::setVisible);
    auto* row=new QHBoxLayout;auto* open=new QPushButton("读取 / 监听",this);auto* save=new QPushButton("导出",this);auto* apply=new QPushButton("应用",this);row->addWidget(open);row->addWidget(save);row->addWidget(apply);panelLayout->addLayout(row);
    status_=new QLabel("blockMeshDict · hex / simpleGrading / arc",this);status_->setWordWrap(true);layout->addWidget(status_);
    dictionary_=new QPlainTextEdit(this);panelLayout->addWidget(dictionary_);
    blocks_ = new QTableWidget(this);
    blocks_->setColumnCount(6);
    blocks_->setHorizontalHeaderLabels({"nx","ny","nz","gx","gy","gz"});
    blocks_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
    layout->addWidget(blocks_);
    const auto selectAxis = [this](int block, int column) {
        const QSignalBlocker selectionSignals(patches_);
        patches_->setCurrentItem(nullptr);
        const bool seedColumn = block >= 0 && column >= 0 && column < 3;
        emit seedAxisSelected(seedColumn ? block : -1, seedColumn ? column : -1);
    };
    connect(blocks_, &QTableWidget::currentCellChanged, this, selectAxis);
    connect(blocks_, &QTableWidget::cellClicked, this, selectAxis);
    connect(patches_, &QTreeWidget::currentItemChanged, this, [this](QTreeWidgetItem* item) {
        const QSignalBlocker block(blocks_);
        blocks_->setCurrentCell(-1, -1);
        if (item && item->data(0, BlockSideRole).isValid()) {
            emit exteriorFaceSelected(item->data(0, BlockIndexRole).toInt(),
                                      item->data(0, BlockSideRole).toInt());
        } else {
            emit exteriorFaceSelected(-1, -1);
        }
    });
    ghostRow_ = new QWidget(this);
    auto* ghostLayout = new QFormLayout(ghostRow_);
    ghostLayout->setContentsMargins(0, 0, 0, 0);
    ghostLayers_ = new QSpinBox(ghostRow_);
    ghostLayers_->setRange(1, std::numeric_limits<int>::max());
    ghostLayout->addRow(QStringLiteral("虚层数 (nGhost)"), ghostLayers_);
    layout->addWidget(ghostRow_);
    connect(ghostLayers_, &QSpinBox::editingFinished, this, [this] {
        if (document_ < 0) return;
        try {
            auto doc = YAML::Load(generation_.toStdString());
            const auto value = ghostLayers_->value();
            if (doc["nGhost"].as<int>() == value) return;
            doc["nGhost"] = value;
            const auto text = QString::fromStdString(YAML::Dump(doc));
            emit documentEdited(document_, 0, text);
            if (generation_ == text) emit operationRecorded("setGhostLayers", {QString::number(value)});
        } catch (const std::exception& e) {
            status_->setText(QString::fromUtf8(e.what()));
        }
    });
    watcher_=new QFileSystemWatcher(this);
    auto* timer=new QTimer(this);timer->setSingleShot(true);timer->setInterval(400);
    connect(watcher_,&QFileSystemWatcher::fileChanged,this,[timer]{timer->start();});
    connect(timer,&QTimer::timeout,this,&BlockMeshWorkspace::readWatchedFile);
    connect(open,&QPushButton::clicked,this,[this]{const auto path=QFileDialog::getOpenFileName(this,"显式读取 blockMeshDict");if(path.isEmpty())return;if(!watcher_->files().isEmpty())watcher_->removePaths(watcher_->files());watched_=path;readWatchedFile();});
    connect(save,&QPushButton::clicked,this,[this]{if(document_<0)return;const auto path=QFileDialog::getSaveFileName(this,"导出 blockMeshDict","blockMeshDict");if(path.isEmpty())return;QSaveFile f(path);const auto data=dictionary_->toPlainText().toUtf8();if(!f.open(QIODevice::WriteOnly)||f.write(data)!=data.size()||!f.commit())status_->setText(f.errorString());else { emit operationRecorded("exportBlockMeshDict",{path}); status_->setText("已导出 "+path); }});
    connect(apply,&QPushButton::clicked,this,&BlockMeshWorkspace::applyDictionary);
    connect(blocks_,&QTableWidget::cellChanged,this,[this](int r,int c){if(document_<0)return;try{auto n=YAML::Load(generation_.toStdString());bool ok=false;const auto value=blocks_->item(r,c)->text();if(c<3){int v=value.toInt(&ok);if(!ok || v<=0)throw std::runtime_error("cells 必须为正整数");n["blocks"][r]["cells"][c]=v;}else{double v=value.toDouble(&ok);if(!ok || !std::isfinite(v) || v<=0)throw std::runtime_error("grading 必须为有限正数");n["blocks"][r]["grading"][c-3]=v;}const auto text=QString::fromStdString(YAML::Dump(n));emit documentEdited(document_,0,text);if(generation_==text)emit operationRecorded(c<3?"setCells":"setGrading",{QString::number(r+1),QStringLiteral("XYZ").mid(c%3,1),value});}catch(const std::exception& e){status_->setText(e.what());}});
    setMeshMode(false);
}
void BlockMeshWorkspace::setMeshMode(bool mesh)
{
    patches_->setVisible(mesh);
    blocks_->setVisible(mesh);
    ghostRow_->setVisible(mesh);
}
void BlockMeshWorkspace::setDocuments(const QVector<ConfigDocument>& documents){
    const auto* current = patches_->currentItem();
    const auto oldIds = current ? current->data(0, FaceVerticesRole).toList() : QVariantList{};
    const int oldBlock = blocks_->currentRow(), oldColumn = blocks_->currentColumn();
    const auto oldSource = source_;
    const QSignalBlocker selectionSignals(patches_);
    document_=-1;generation_.clear();dictionary_->clear();patches_->clear();const QSignalBlocker block(blocks_);blocks_->setRowCount(0);
    for(int i=0;i<documents.size();++i){const auto& e=documents[i].entries().front();if(e.section!="mesh" || e.sectionLabel!="generation")continue;document_=i;if(source_!=documents[i].path()){source_=documents[i].path();watched_.clear();if(!watcher_->files().isEmpty())watcher_->removePaths(watcher_->files());}generation_=e.value;try{populatePatches(documents[i].path());dictionary_->setPlainText(exportBlockMesh(generation_));auto n=YAML::Load(generation_.toStdString());ghostLayers_->setValue(n["nGhost"].as<int>());blocks_->setRowCount(n["blocks"].size());for(int r=0;r<blocks_->rowCount();++r)for(int c=0;c<6;++c)blocks_->setItem(r,c,new QTableWidgetItem(QString::fromStdString(n["blocks"][r][c<3?"cells":"grading"][c%3].Scalar())));}catch(const std::exception& error){status_->setText(error.what());}break;}
    setEnabled(document_>=0);
    if (oldSource == source_ && oldBlock >= 0 && oldBlock < blocks_->rowCount()) {
        blocks_->setCurrentCell(oldBlock, oldColumn);
        if (oldColumn >= 0 && oldColumn < 3) {
            emit seedAxisSelected(oldBlock, oldColumn);
            return;
        }
    }
    if (oldSource == source_ && !oldIds.isEmpty()) {
        for (int i = 0; i < patches_->topLevelItemCount(); ++i) {
            const auto* body = patches_->topLevelItem(i);
            for (int j = 0; j < body->childCount(); ++j) {
                auto* face = body->child(j);
                if (face->data(0, FaceVerticesRole).toList() != oldIds) continue;
                patches_->setCurrentItem(face);
                emit exteriorFaceSelected(face->data(0, BlockIndexRole).toInt(),
                                          face->data(0, BlockSideRole).toInt());
                return;
            }
        }
    }
    emit exteriorFaceSelected(-1, -1);
}
void BlockMeshWorkspace::populatePatches(const QString& path)
{
    if (patches_->isHidden()) return;
    MeshParameters parameters;
    MeshIO::readParameters(path.toStdString(), parameters, true);
    const auto owners = MeshGen::blockFaceOwners(parameters.blocks);
    std::map<MeshGen::BlockFace, const MeshFacePatch*> assigned;
    for (const auto& patch : parameters.facePatches)
        for (const auto& face : patch.faces)
            assigned.emplace(MeshGen::faceKey(face), &patch);

    for (std::size_t i = 0; i < parameters.blocks.size(); ++i) {
        auto* body = new QTreeWidgetItem(patches_, {QStringLiteral("Body %1").arg(i + 1)});
        for (int side = 0; side < MeshGen::hexFaces.size(); ++side) {
            const auto face = MeshGen::blockFace(parameters.blocks[i], side);
            const auto key = MeshGen::faceKey(face);
            if (owners.at(key) != 1) continue;
            const auto found = assigned.find(key);
            const auto* patch = found == assigned.end() ? nullptr : found->second;
            auto* item = new QTreeWidgetItem(body, {QStringLiteral("面 %1").arg(side + 1),
                patch ? QString::fromStdString(patch->name) : QStringLiteral("未分配"),
                patch ? QString::fromStdString(patch->type) : QString()});
            QVariantList ids;
            QStringList labels;
            for (int id : face) {
                ids.append(id);
                labels.append(QString::number(id));
            }
            item->setData(0, FaceVerticesRole, ids);
            item->setData(0, BlockIndexRole, static_cast<int>(i));
            item->setData(0, BlockSideRole, side);
            item->setToolTip(0, QStringLiteral("顶点 %1。双击可编辑 patch。").arg(labels.join(", ")));
        }
        body->setExpanded(true);
    }
}

void BlockMeshWorkspace::editPatch(QTreeWidgetItem* item)
{
    const auto ids = item->data(0, FaceVerticesRole).toList();
    if (document_ < 0 || ids.size() != 4) return;
    const auto originalGeneration = generation_;
    const auto originalSource = source_;
    const auto previous = item->text(2).isEmpty() ? QString() : item->text(1);
    QDialog dialog(this);
    dialog.setWindowTitle(QStringLiteral("为外露面分配 Patch"));
    auto* form = new QFormLayout(&dialog);
    auto* name = new QLineEdit(previous, &dialog);
    name->setPlaceholderText(QStringLiteral("留空可取消分配"));
    auto* type = new QComboBox(&dialog);
    type->addItems({"patch", "wall"});
    if (!previous.isEmpty()) type->setCurrentText(item->text(2));
    form->addRow(QStringLiteral("名称"), name);
    form->addRow(QStringLiteral("类型（同名组共用）"), type);
    auto* buttons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel, &dialog);
    form->addRow(buttons);
    connect(buttons, &QDialogButtonBox::accepted, &dialog, &QDialog::accept);
    connect(buttons, &QDialogButtonBox::rejected, &dialog, &QDialog::reject);
    if (dialog.exec() != QDialog::Accepted) return;

    try {
        if (generation_ != originalGeneration || source_ != originalSource)
            throw std::runtime_error("网格声明已改变，请重新选择要编辑的面。");
        const auto target = name->text().trimmed();
        static const QRegularExpression word("^[A-Za-z_][A-Za-z0-9_]*$");
        if (!target.isEmpty() && (!word.match(target).hasMatch() || target.compare(QStringLiteral("all"), Qt::CaseInsensitive) == 0))
            throw std::runtime_error("请输入合法的 patch 名称，all 为保留名称。");
        MeshGen::BlockFace face;
        YAML::Node faceNode(YAML::NodeType::Sequence);
        for (int i = 0; i < 4; ++i) {
            face[i] = ids[i].toInt();
            faceNode.push_back(face[i]);
        }
        const auto key = MeshGen::faceKey(face);
        auto doc = YAML::Load(generation_.toStdString());
        YAML::Node edited(YAML::NodeType::Sequence);
        bool assigned = false;
        for (const auto& group : doc["patches"]) {
            const auto groupName = QString::fromStdString(group["name"].as<std::string>());
            auto entry = YAML::Clone(group);
            YAML::Node faces(YAML::NodeType::Sequence);
            for (const auto& original : group["faces"]) {
                const MeshGen::BlockFace candidate{original[0].as<int>(), original[1].as<int>(),
                                                   original[2].as<int>(), original[3].as<int>()};
                if (MeshGen::faceKey(candidate) != key) faces.push_back(original);
            }
            if (groupName == target) {
                const auto kind = type->currentText().toStdString();
                if (groupName != previous && entry["type"].as<std::string>("patch") != kind)
                    throw std::runtime_error("已有同名 patch 的类型不同，请选择该组的类型。");
                entry["type"] = kind;
                faces.push_back(faceNode);
                assigned = true;
            }
            if (faces.size() == 0 && groupName == previous) continue;
            entry["faces"] = faces;
            edited.push_back(entry);
        }
        if (!target.isEmpty() && !assigned) {
            YAML::Node patch;
            patch["name"] = target.toStdString();
            patch["type"] = type->currentText().toStdString();
            patch["faces"].push_back(faceNode);
            edited.push_back(patch);
        }
        doc["patches"] = edited;
        const auto text = QString::fromStdString(YAML::Dump(doc));
        const auto patchType = type->currentText();
        QStringList arguments{target, patchType};
        for (int id : face) arguments.append(QString::number(id));
        emit documentEdited(document_, 0, text);
        if (generation_ == text) emit operationRecorded("assignPatch", arguments);
    } catch (const std::exception& error) {
        status_->setText(QString::fromUtf8(error.what()));
    }
}

void BlockMeshWorkspace::readWatchedFile(){QFile f(watched_);if(!f.open(QIODevice::ReadOnly)){status_->setText(f.errorString());return;}dictionary_->setPlainText(QString::fromUtf8(f.readAll()));if(!watcher_->files().contains(watched_))watcher_->addPath(watched_);applyDictionary();}
void BlockMeshWorkspace::applyDictionary(){if(document_<0)return;try{const auto native=importBlockMesh(dictionary_->toPlainText(),generation_);emit documentEdited(document_,0,native);if(generation_==native){emit operationRecorded("applyBlockMeshDict",{watched_});status_->setText("已提交网格生成设置。物理边界条件在 Setting 中编辑。");}}catch(const std::exception& e){status_->setText(e.what());}}
}
