/// @file
/// @brief 从已注册文档解析项目模块、文件和结果位置，供 GUI 操作。

#include "app/application/SF_inspection.h"
#include "SF_project.h"
#include "app/application/model/SF_caseTemplate.h"
#include "app/application/model/SF_model.h"
#include "infrastructure/io/case/SF_case.h"
#include "infrastructure/io/mesh/SF_meshParameters.h"
#include "infrastructure/mesh/createMesh/SF_meshGen.h"
#include "infrastructure/mesh/MultiBlockMesh/SF_MultiBlockMesh.h"
#include "infrastructure/io/serialization/SF_serialization.h"
#include <QDir>
#include <QFile>
#include <QFileInfo>
#include <QLockFile>
#include <QSaveFile>
#include <QTemporaryDir>
#include <algorithm>
#include <filesystem>
#include <map>
namespace SF::GUI {
namespace {
bool reject(QString* error,const std::exception& e){if(error)*error=QString::fromUtf8(e.what());return false;}
void put(const QString& path,const QByteArray& data){QDir().mkpath(QFileInfo(path).absolutePath());QSaveFile f(path);if(!f.open(QIODevice::WriteOnly)||f.write(data)!=data.size()||!f.commit())throw std::runtime_error(("Cannot save "+path).toStdString());}
Model::Description description(const QString& dir){return CaseIO::read(dir.toStdString());}
void lockForWrite(QLockFile& lock)
{
    lock.setStaleLockTime(0);
    if (!lock.tryLock())
        throw std::runtime_error("算例正在被其他 Sonic 应用写入，或目录不可写。");
}

QString writeLockPath(const QString& directory)
{
    return QDir(directory).filePath(".sonic-case.lock");
}

using Parameters = Model::Parameters;

Parameters draftBody(const QString& directory, const std::string& object, const std::string& type)
{
    const auto entry = [](const char* role, const char* path) {
        return Parameters{{"type", role}, {"file", path}};
    };
    if (object == "case")
        return {{"formatVersion", 1}, {"name", QFileInfo(directory).fileName().toStdString()}};
    if (object == "mesh" && type == "registry")
        return {{"files", Parameters::array()},
                {"generation", entry("structuredMesh", "mesh/generation.yaml")}};
    if (object == "mesh" && type == "generation")
        return {{"scale", 1.0}, {"nGhost", 3}, {"vertices", Parameters::array()},
                {"blocks", Parameters::array()}, {"edges", Parameters::array()},
                {"patches", Parameters::array()}};
    if (object == "solver" && type == "registry")
        return {{"runtime", entry("runtime", "solvers/runtime.yaml")},
                {"algorithm", entry("algorithm", "solvers/algorithm.yaml")},
                {"numerics", entry("numerics", "solvers/numerics.yaml")},
                {"equations", entry("equationSystem", "solvers/equations.yaml")}};
    if (object == "solver" && type == "numerics")
        return {{"boundaryReconstruction", {{"method", "Linear"}}}};
    if (object == "fields" && type == "registry")
        return {{"internalField", entry("internalField", "fields/internalField.yaml")},
                {"boundaries", entry("boundary", "fields/boundaries.yaml")}};
    return Parameters::object();
}

void createDraftDocuments(const QString& directory)
{
    QLockFile lock(writeLockPath(directory));
    QStringList created;
    try {
        (void)CaseIO::read(directory.toStdString(), CaseIO::ReadPurpose::Edit,
            [&](const auto& file, const auto& object, const auto& identity) {
                if (!lock.isLocked()) lockForWrite(lock);
                const auto path = QString::fromStdString(file);
                if (QFileInfo::exists(path)) return;
                namespace fs = std::filesystem;
                const auto relative = fs::relative(fs::weakly_canonical(fs::path(file).parent_path()),
                                                   fs::weakly_canonical(directory.toStdString()));
                if (relative.empty() || relative.is_absolute() || *relative.begin() == "..")
                    throw std::runtime_error("缺失文档的位置超出工作目录。");
                auto body = draftBody(directory, object, identity);
                body["SonicFile"] = {{"object", object}, {"type", identity}};
                const auto bytes = QByteArray::fromStdString(body.dump(2) + '\n');
                QFile output(path);
                if (!QDir().mkpath(QFileInfo(path).absolutePath())
                    || !output.open(QIODevice::WriteOnly | QIODevice::NewOnly))
                    throw std::runtime_error(("无法创建缺失的配置文件：" + path).toStdString());
                created.append(path);
                if (output.write(bytes) != bytes.size() || !output.flush())
                    throw std::runtime_error(("无法写入配置文件：" + path).toStdString());
            });
    } catch (...) {
        for (const auto& path : created) QFile::remove(path);
        throw;
    }
}

void validateDraft(const Model::Description& model)
{
    if (model.meshGeneration.empty()) return;
    MeshParameters geometry;
    MeshIO::decodeParameters(model.meshGeneration, geometry, true);
}

void commit(const Model::Description& model,const QString& directory, bool settingsOnly = false) {
    QTemporaryDir stage(QDir(directory).filePath(".native-composition-XXXXXX"));
    if(!stage.isValid())throw std::runtime_error("Cannot stage native composition");
    CaseIO::write(model,stage.path().toStdString());auto candidate=CaseIO::read(stage.path().toStdString());
    validateDraft(candidate);
    const auto existing = settingsOnly ? description(directory).comments
                                       : decltype(model.comments){};
    std::map<QString,QByteArray> previous;
    std::vector<QString> changed;
    try {
        for(const auto& document:candidate.comments) {
            const QString relative=QString::fromStdString(document.first);
            if (settingsOnly && !relative.startsWith("solvers/")
                && !relative.startsWith("models/") && !relative.startsWith("fields/")) continue;
            const QString target=QDir(directory).filePath(relative);
            QFile old(target);if(old.exists()) {
                if (settingsOnly) {
                    if (!existing.count(document.first))
                        throw std::runtime_error(("默认设置与未注册文件重名：" + relative).toStdString());
                    const auto oldDoc = Serialization::readSonicFile(target.toStdString());
                    const auto newDoc = Serialization::readSonicFile(
                        QDir(stage.path()).filePath(relative).toStdString());
                    if (oldDoc.object == newDoc.object && oldDoc.type == newDoc.type
                        && oldDoc.body == newDoc.body) continue;
                }
                if(!old.open(QIODevice::ReadOnly))throw std::runtime_error("Cannot read document before replacement");
                previous[target]=old.readAll();
            }
            QFile source(QDir(stage.path()).filePath(relative));
            if(!source.open(QIODevice::ReadOnly))throw std::runtime_error("Cannot read validated staged document");
            put(target,source.readAll());changed.push_back(target);
        }
    } catch(...) {
        for(const auto& target:changed)if(previous.count(target))put(target,previous.at(target));
        else QFile::remove(target);
        throw;
    }
}

ProjectModuleKind kind(const ConfigEntry& header) {
    if(header.section=="mesh")return header.sectionLabel=="generation" ? ProjectModuleKind::Geometry : ProjectModuleKind::Mesh;
    if(header.section=="fields") {
        if(header.sectionLabel=="internalField")return ProjectModuleKind::InitialCondition;
        if(header.sectionLabel=="boundaries")return ProjectModuleKind::BoundaryCondition;
    }
    return ProjectModuleKind::Solver;
}
}
bool CaseProject::open(const QString& directory,QString* error) {
    try {
        const QString absolute=QFileInfo(directory).absoluteFilePath();
        if (!QDir(absolute).exists())
            throw std::runtime_error("工作目录不存在。");
        createDraftDocuments(absolute);
        const auto old=directory_;directory_=absolute;casePath_=absolute;
        if(!reload(error)){directory_=old;casePath_=old;return false;}return true;
    }catch(const std::exception& e){return reject(error,e);}
}
bool CaseProject::reload(QString* error) {
    try {
        const auto m=description(directory_);
        const bool createsMesh = m.runtime.value("createMesh", false);
        QStringList meshFiles;
        for (const auto& file : m.mesh.at("files").get<std::vector<std::string>>())
            meshFiles.append(QDir(directory_).filePath(QString::fromStdString(file)));
        QVector<ConfigDocument> documents;QVector<ProjectModule> modules;
        for(const auto& entry:m.comments) {
            ConfigDocument doc;const QString path=QDir(directory_).filePath(QString::fromStdString(entry.first));
            if(!doc.load(path,error))return false;
            ProjectModule module;module.kind=kind(doc.entries().front());module.title=QString::fromStdString(entry.first);
            module.documentIndex=documents.size();module.entries={{static_cast<int>(documents.size()),0}};
            for(const auto& object:m.objects)if(object.source==path.toStdString()) {
                module.optional=object.category=="models";
                if(object.type=="turbulence")module.kind=ProjectModuleKind::Turbulence;
                else if(object.type=="IBM")module.kind=ProjectModuleKind::IBM;
                else if(object.type=="multiPhase")module.kind=ProjectModuleKind::Multiphase;
                const auto& params=object.parameters;
                const bool disabled=params.value("enabled",true)==false || (params.contains(object.name) && params.at(object.name).is_object() && !params.at(object.name).value("enabled",true));
                module.enabled=!disabled;
                if(disabled)module.title+=" [configured, inactive]";
            }
            documents.push_back(std::move(doc));modules.push_back(std::move(module));
        }
        ProjectModule output;output.kind=ProjectModuleKind::Output;output.title="Results";modules.push_back(output);
        documents_=std::move(documents);modules_=std::move(modules);
        createsMesh_ = createsMesh;
        meshFiles_=std::move(meshFiles);return true;
    }catch(const std::exception& e){return reject(error,e);}
}
bool CaseProject::setValue(int di,int ei,const QString& value,QString* error) {
    if(di<0||di>=documents_.size()){if(error)*error="Invalid native document";return false;}
    const auto old=documents_[di];if(!documents_[di].setValue(ei,value,error))return false;
    if(!saveAll(error)){documents_[di]=old;return false;}return reload(error);
}
bool CaseProject::saveAll(QString* error) const {
    QLockFile lock(writeLockPath(directory_));
    std::map<QString, QByteArray> originals;
    std::vector<QString> committed;
    try {
        lockForWrite(lock);
        const auto current = description(directory_);
        QTemporaryDir stage(QDir(directory_).filePath(".native-edit-XXXXXX"));
        if (!stage.isValid()) throw std::runtime_error("Cannot stage native documents");
        std::map<QString, const ConfigDocument*> edits;
        for (const auto& document : documents_) {
            if (document.dirty()) edits.emplace(document.path(), &document);
        }
        for (const auto& entry : current.comments) {
            const auto relative = QString::fromStdString(entry.first);
            const auto path = QDir(directory_).filePath(relative);
            QFile input(path);
            if (!input.open(QIODevice::ReadOnly)) throw std::runtime_error("Cannot read existing document");
            const auto bytes = input.readAll();
            const auto edit = edits.find(path);
            if (edit == edits.end()) {
                put(QDir(stage.path()).filePath(relative), bytes);
                continue;
            }
            if (bytes != edit->second->originalBytes()) {
                throw std::runtime_error(("文件已在其他窗口中修改，请重新打开算例后再编辑：" + relative).toStdString());
            }
            originals.emplace(path, bytes);
            put(QDir(stage.path()).filePath(relative), edit->second->entries().front().value.toUtf8());
        }
        if (originals.size() != edits.size())
            throw std::runtime_error("算例的注册项已变更，请重新打开算例。");
        auto validated = description(stage.path());
        validateDraft(validated);
        for (const auto& edit : edits) {
            put(edit.first, edit.second->entries().front().value.toUtf8());
            committed.push_back(edit.first);
        }
        return true;
    } catch(const std::exception& errorValue) {
        for (const auto& path : committed) put(path, originals.at(path));
        return reject(error, errorValue);
    }
}

bool CaseProject::addOptionalModule(ProjectModuleKind selected,QString* error) {
    try {
        QLockFile lock(writeLockPath(directory_));
        lockForWrite(lock);
        auto m=description(directory_);std::string name;
        if(selected==ProjectModuleKind::Turbulence)name="turbulence";
        else if(selected==ProjectModuleKind::IBM)name="IBM";
        else if(selected==ProjectModuleKind::MRF)name="MRF";
        else throw std::runtime_error("Unsupported module template; edit the native registry/document explicitly");
        for(const auto& object:m.objects)if(object.name==name)throw std::runtime_error("Module already registered");
        Model::ObjectDescriptor o;o.name=o.type=name;o.category="models";
        o.parameters={{"enabled",false}};
        if(name=="turbulence")o.parameters["simulationType"]="laminar";
        if(name=="IBM")o.parameters={{"IBM",{{"enabled",false},{"type","ghost"},
            {"wallClosure","stationaryNoSlipAdiabatic"},
            {"boundaryReconstruction",{{"method","ConstrainedPolynomial"}}},{"nearWallFlux","LowOrder"}}}};
        m.objects.push_back(o);commit(m,directory_);return reload(error);
    }catch(const std::exception& e){return reject(error,e);}
}
void CaseProject::registerMeshFile(const QString& fileName)
{
    const auto path = QDir(directory_).filePath("mesh/mesh.yaml");
    auto registry = Serialization::readSonicFile(path.toStdString());
    registry.body["files"] = {fileName.toStdString()};
    QTemporaryDir stage(QDir(directory_).filePath(".mesh-registry-XXXXXX"));
    if (!stage.isValid()) throw std::runtime_error("Cannot stage mesh registry");
    const auto staged = QDir(stage.path()).filePath("mesh.yaml");
    Serialization::writeSonicFile(registry, staged.toStdString());
    QFile input(staged);
    if (!input.open(QIODevice::ReadOnly)) throw std::runtime_error("Cannot read staged mesh registry");
    put(path, input.readAll());
}

bool CaseProject::applyDefaultSettings(QString* error)
{
    try {
        QLockFile lock(writeLockPath(directory_));
        lockForWrite(lock);
        auto model = description(directory_);
        const auto defaults = Application::nativeCaseTemplate(directory_.toStdString());
        for (const auto& [key, value] : defaults.runtime.items())
            if (!model.runtime.contains(key)) model.runtime[key] = value;
        if (model.numerics.empty() || (model.numerics.size() == 1
                && model.numerics.contains("boundaryReconstruction"))) {
            for (const auto& [key, value] : defaults.numerics.items())
                if (!model.numerics.contains(key)) model.numerics[key] = value;
        }
        if (model.fields.empty()) {
            model.fields = defaults.fields;
            for (auto& field : model.fields) field.boundaries = Parameters::object();
        }
        for (const auto& preset : defaults.objects) {
            const auto exists = std::any_of(model.objects.begin(), model.objects.end(), [&](const auto& item) {
                return item.category == preset.category && item.name == preset.name;
            });
            if (!exists) {
                if (preset.name == "execution" && !model.solver.empty()) continue;
                model.objects.push_back(preset);
            } else if (preset.name == "equations") {
                for (auto& item : model.objects)
                    if (item.category == "solver" && item.name == "equations" && item.parameters.empty())
                        item.parameters = preset.parameters;
            }
        }
        commit(model, directory_, true);
        return reload(error);
    } catch (const std::exception& exception) {
        return reject(error, exception);
    }
}

bool CaseProject::setMeshFile(const QString& fileName, QString* error)
{
    try {
        QLockFile lock(writeLockPath(directory_));
        lockForWrite(lock);
        registerMeshFile(fileName);
        return reload(error);
    } catch (const std::exception& exception) {
        return reject(error, exception);
    }
}

bool CaseProject::importMesh(const QString& source,QString* error,bool replaceGenerated) {
    QLockFile lock(writeLockPath(directory_));
    const auto target=QDir(directory_).filePath("mesh/"+QFileInfo(source).fileName());
    QByteArray previous;bool replaced=false,existed=false;
    try {
        lockForWrite(lock);
        existed=QFileInfo(target).exists();
        if (replaceGenerated) {
            if (!QFileInfo(source).isFile() || QFileInfo(source).size() == 0)
                throw std::runtime_error("网格生成完成后没有找到 SFM 输出。");
            const auto snapshot = QFileInfo(source).dir().filePath("generation.yaml");
            const auto input = Serialization::readSonicFile(snapshot.toStdString());
            if (input.body != description(directory_).meshGeneration)
                throw std::runtime_error("生成期间几何已改变，请重新生成网格。");
        } else {
            const auto inspection=Application::inspectCase(directory_.toStdString());
            MultiBlockMesh mesh;
            if(!mesh.loadFiles(QFileInfo(source).absolutePath().toStdString(),
                {QFileInfo(source).fileName().toStdString()},inspection.mesh))
                throw std::runtime_error("Invalid/unsupported SFM payload: production mesh reload failed");
        }
        if(source!=target) {
            if(existed && !replaceGenerated)throw std::runtime_error("Existing SFM is not overwritten by import");
            if(existed){QFile old(target);if(!old.open(QIODevice::ReadOnly))throw std::runtime_error("Cannot preserve previous generated mesh");previous=old.readAll();}
            QFile input(source);if(!input.open(QIODevice::ReadOnly))throw std::runtime_error("Cannot read SFM payload");
            put(target,input.readAll());replaced=true;
        }
        registerMeshFile(QDir(directory_).relativeFilePath(target));
        return reload(error);
    }catch(const std::exception& e){if(replaced){if(existed)put(target,previous);else QFile::remove(target);}return reject(error,e);}
}
bool CaseProject::importStl(const QString& source,QString* error) {
    try {QLockFile lock(writeLockPath(directory_));lockForWrite(lock);auto m=description(directory_);const auto name=QFileInfo(source).completeBaseName().toStdString();for(const auto& o:m.objects)if(o.name==name)throw std::runtime_error("Geometry already registered");
        QDir().mkpath(QDir(directory_).filePath("mesh/geometry"));const auto target=QDir(directory_).filePath("mesh/geometry/"+QFileInfo(source).fileName());if(!QFile::copy(source,target))throw std::runtime_error("Cannot copy STL");
        Model::ObjectDescriptor o;o.name=name;o.category="models";o.type="geometry";o.parameters={{"file",QDir(directory_).relativeFilePath(target).toStdString()}};m.objects.push_back(o);commit(m,directory_);return reload(error);
    }catch(const std::exception& e){return reject(error,e);}
}
bool CaseProject::writeGeometry(const GeometrySketch& sketch,QString* error) {
    try {
        QLockFile lock(writeLockPath(directory_));
        lockForWrite(lock);
        if(sketch.points.size()!=4)throw std::runtime_error("Unsupported sketch topology: native extrusion requires four ordered corners; edit structuredMesh for multiblock geometry");
        auto m=description(directory_);using P=Model::Parameters;P vertices=P::array();for(double z:{0.,.1})for(const auto& p:sketch.points)vertices.push_back({p.x(),p.y(),z});
        P edges=P::array();for(const auto& arc:sketch.arcs)for(int offset:{0,4})edges.push_back({{"type","arc"},{"vertices",{arc.start+offset,arc.end+offset}},{"point",{arc.middle.x(),arc.middle.y(),offset?.1:0.}}});
        auto g=m.meshGeneration;
        if(g.empty())throw std::runtime_error("Register structuredMesh generation before editing geometry");
        g["vertices"]=vertices;g["edges"]=edges;
        m.meshGeneration=g;commit(m,directory_);return reload(error);
    }catch(const std::exception& e){return reject(error,e);}
}
bool CaseProject::setOutputTaskName(const QString& task,QString* error) {
    try {QLockFile lock(writeLockPath(directory_));lockForWrite(lock);if(task.isEmpty()||task.contains('/')||task.contains('\\')||task=="..")throw std::runtime_error("Invalid output task name");auto m=description(directory_);m.runtime["output"]["jobName"]=task.toStdString();commit(m,directory_);return reload(error);}catch(const std::exception& e){return reject(error,e);}
}
QString CaseProject::moduleFile(ProjectModuleKind requested) const {for(const auto& m:modules_)if(m.kind==requested && m.documentIndex>=0)return documents_[m.documentIndex].path();return {};}
QString CaseProject::resultDirectory() const {const auto m=description(directory_);return QDir(directory_).filePath(QString::fromStdString(m.runtime.value("output",Model::Parameters::object()).value("outputDir",std::string("result"))));}
QString CaseProject::outputTaskName() const {const auto m=description(directory_);return QString::fromStdString(m.runtime.value("output",Model::Parameters::object()).value("jobName",m.name));}
QStringList CaseProject::outputTaskNames() const{return {outputTaskName()};}
}
