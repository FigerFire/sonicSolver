/// @file
/// @brief 在受支持的 blockMeshDict 子集与原生网格生成描述之间显式转换。

#include "SF_blockMesh.h"
#include <QRegularExpression>
#include <QStringList>
#include <yaml-cpp/yaml.h>
#include <cmath>
#include <stdexcept>
namespace SF::GUI {
namespace {
struct Tokens {
    QStringList words;int at=0;
    explicit Tokens(QString text) {
        text.remove(QRegularExpression("/\\*[\\s\\S]*?\\*/|//[^\\n]*"));
        auto matches=QRegularExpression("[(){};]|[^\\s(){};]+").globalMatch(text);
        while(matches.hasNext())words<<matches.next().captured();
    }
    QString take(){if(at>=words.size())throw std::runtime_error("Unexpected end of blockMeshDict");return words[at++];}
    void require(const QString& expected){if(take()!=expected)throw std::runtime_error(("Expected "+expected+" in blockMeshDict").toStdString());}
    bool next(const QString& token)const{return at<words.size() && words[at]==token;}
    YAML::Node vector(int count,bool integer=false){require("(");YAML::Node node(YAML::NodeType::Sequence);for(int i=0;i<count;++i){bool ok=false;const auto text=take();const double n=text.toDouble(&ok);if(!ok||!std::isfinite(n)||(integer && (std::floor(n)!=n || n<0 || n>2147483647)))throw std::runtime_error("Invalid numeric blockMesh component");if(integer)node.push_back(int(n));else node.push_back(n);}require(")");return node;}
    void semicolon(){if(next(";"))take();}
};
QString vectorText(const YAML::Node& node){QStringList a;for(const auto& n:node)a<<QString::fromStdString(n.Scalar());return "("+a.join(" ")+")";}
}
QString importBlockMesh(const QString& text,const QString& generation) {
    auto result=YAML::Load(generation.toStdString());Tokens t(text);
    YAML::Node vertices,blocks,edges(YAML::NodeType::Sequence),patches;
    bool haveVertices=false,haveBlocks=false,haveBoundary=false,haveScale=false,haveEdges=false;
    while(t.at<t.words.size()){
        const auto key=t.take();
        if(key=="FoamFile"){t.require("{");int depth=1;while(depth){auto s=t.take();if(s=="{")++depth;if(s=="}")--depth;}t.semicolon();}
        else if(key=="convertToMeters" || key=="scale") {if(haveScale)throw std::runtime_error("Duplicate blockMesh scale");haveScale=true;bool ok=false;double value=t.take().toDouble(&ok);if(!ok||!std::isfinite(value)||value<=0)throw std::runtime_error("Invalid blockMesh scale");result["scale"]=value;t.require(";");}
        else if(key=="vertices"){if(haveVertices)throw std::runtime_error("Duplicate vertices");haveVertices=true;vertices=YAML::Node(YAML::NodeType::Sequence);t.require("(");while(!t.next(")"))vertices.push_back(t.vector(3));t.require(")");t.semicolon();}
        else if(key=="blocks"){if(haveBlocks)throw std::runtime_error("Duplicate blocks");haveBlocks=true;blocks=YAML::Node(YAML::NodeType::Sequence);t.require("(");while(!t.next(")")){t.require("hex");YAML::Node b;b["vertices"]=t.vector(8,true);b["cells"]=t.vector(3,true);t.require("simpleGrading");b["grading"]=t.vector(3);blocks.push_back(b);}t.require(")");t.semicolon();}
        else if(key=="edges"){if(haveEdges)throw std::runtime_error("Duplicate edges");haveEdges=true;t.require("(");while(!t.next(")")){t.require("arc");YAML::Node e;e["type"]="arc";YAML::Node ids(YAML::NodeType::Sequence);for(int i=0;i<2;++i){bool ok=false;int v=t.take().toInt(&ok);if(!ok||v<0)throw std::runtime_error("Invalid arc endpoint");ids.push_back(v);}e["vertices"]=ids;e["point"]=t.vector(3);edges.push_back(e);}t.require(")");t.semicolon();}
        else if(key=="boundary"){if(haveBoundary)throw std::runtime_error("Duplicate boundary");haveBoundary=true;patches=YAML::Node(YAML::NodeType::Sequence);t.require("(");while(!t.next(")")){YAML::Node p;p["name"]=t.take().toStdString();t.require("{");bool faces=false;while(!t.next("}")){auto entry=t.take();if(entry=="type"){auto type=t.take();if(p["type"])throw std::runtime_error("Duplicate patch type");if(type!="patch" && type!="wall")throw std::runtime_error("Patch type must be patch or wall; configure physical BC in fields");p["type"]=type.toStdString();t.require(";");}else if(entry=="faces"){if(faces)throw std::runtime_error("Duplicate patch faces");faces=true;YAML::Node f(YAML::NodeType::Sequence);t.require("(");while(!t.next(")"))f.push_back(t.vector(4,true));t.require(")");t.require(";");p["faces"]=f;}else throw std::runtime_error("Unsupported blockMesh boundary attribute");}t.require("}");if(!faces)throw std::runtime_error("Missing patch faces");patches.push_back(p);}t.require(")");t.semicolon();}
        else if(key=="mergePatchPairs"){t.require("(");t.require(")");t.semicolon();}
        else throw std::runtime_error(("Unsupported blockMesh entry: "+key+"; supports hex/simpleGrading/arc/geometric patches").toStdString());
    }
    if(!haveVertices||!haveBlocks||!haveBoundary)throw std::runtime_error("blockMeshDict requires vertices, blocks and boundary");
    if(!haveScale)result["scale"]=1.;
    result["vertices"]=vertices;result["blocks"]=blocks;result["edges"]=edges;result["patches"]=patches;
    return QString::fromStdString(YAML::Dump(result))+"\n";
}
QString exportBlockMesh(const QString& generation) {
    auto n=YAML::Load(generation.toStdString());
    QString text="FoamFile\n{\n version 2.0;\n format ascii;\n class dictionary;\n object blockMeshDict;\n}\nconvertToMeters "+QString::fromStdString(n["scale"]?n["scale"].Scalar():"1")+";\nvertices\n(\n";
    for(auto v:n["vertices"])text+=" "+vectorText(v)+"\n";text+=");\nblocks\n(\n";
    for(auto b:n["blocks"])text+=" hex "+vectorText(b["vertices"])+" "+vectorText(b["cells"])+" simpleGrading "+vectorText(b["grading"])+"\n";
    text+=");\nedges\n(\n";for(auto e:n["edges"]){if(e["type"].as<std::string>()!="arc")throw std::runtime_error("Unsupported edge export");text+=" arc "+QString::number(e["vertices"][0].as<int>())+" "+QString::number(e["vertices"][1].as<int>())+" "+vectorText(e["point"])+"\n";}
    text+=");\nboundary\n(\n";for(auto p:n["patches"]){const auto name=QString::fromStdString(p["name"].as<std::string>());if(!QRegularExpression("^[A-Za-z_][A-Za-z0-9_]*$").match(name).hasMatch())throw std::runtime_error("Patch name cannot be exported as a blockMesh word");const auto type=QString::fromStdString(p["type"].as<std::string>("patch"));if(type!="patch" && type!="wall")throw std::runtime_error("Patch type must be patch or wall");text+=" "+name+"\n {\n type "+type+";\n faces\n (\n";for(auto f:p["faces"])text+=" "+vectorText(f)+"\n";text+=" );\n }\n";}return text+");\nmergePatchPairs ();\n";
}
}
