/// @file
/// @brief 把 WHAT 表达式投影为显示公式，并将支持的 LaTeX 子集解析回声明。

#include "SF_formulaView.h"
#include <QStringList>
#include <QRegularExpression>
#include <cmath>
#include <stdexcept>
namespace SF::GUI {
QString formulaLatex(const System::FormulaExpr& e){
    using K=System::FormulaExpr::Kind;
    if(e.kind()==K::Symbol)return "\\mathrm{"+QString::fromStdString(e.name())+"}";
    if(e.kind()==K::Constant)return QString::number(e.constant(),'g',17);
    QStringList args;for(const auto& a:e.arguments())args<<formulaLatex(a);
    if(e.kind()==K::Add)return "("+args[0]+" + "+args[1]+")";
    if(e.kind()==K::Subtract)return "("+args[0]+" - "+args[1]+")";
    if(e.kind()==K::Multiply)return "("+args[0]+" \\cdot "+args[1]+")";
    if(e.kind()==K::Divide)return "\\frac{"+args[0]+"}{"+args[1]+"}";
    if(e.kind()==K::Negate)return "-("+args[0]+")";
    return "\\operatorname{"+QString::fromStdString(e.name())+"}("+args.join(", ")+")";
}
QString formulaMathML(const System::FormulaExpr& e){
    using K=System::FormulaExpr::Kind;using O=Math::Op;
    if(e.kind()==K::Symbol)return "<mi>"+QString::fromStdString(e.name()).toHtmlEscaped()+"</mi>";
    if(e.kind()==K::Constant)return "<mn>"+QString::number(e.constant(),'g',12)+"</mn>";
    QStringList a;for(const auto& x:e.arguments())a<<formulaMathML(x);
    if(e.kind()==K::Add || e.kind()==K::Subtract || e.kind()==K::Multiply)return "<mrow><mo>(</mo>"+a[0]+"<mo>"+(e.kind()==K::Add?"+":e.kind()==K::Subtract?"−":"·")+"</mo>"+a[1]+"<mo>)</mo></mrow>";
    if(e.kind()==K::Divide)return "<mfrac>"+a[0]+a[1]+"</mfrac>";
    if(e.kind()==K::Negate)return "<mrow><mo>−</mo>"+a[0]+"</mrow>";
    if(e.operation()==O::Ddt)return "<mfrac><mrow><mo>∂</mo>"+a[0]+"</mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>";
    if(e.operation()==O::Grad || e.operation()==O::Div)return "<mrow><mo>∇</mo>"+(e.operation()==O::Div?QString("<mo>·</mo>"):QString())+"<mo>(</mo>"+a.join("<mo>,</mo>")+"<mo>)</mo></mrow>";
    if(e.operation()==O::Pow && a.size()==2)return "<msup>"+a[0]+a[1]+"</msup>";
    return "<mrow><mi>"+QString::fromStdString(e.name()).toHtmlEscaped()+"</mi><mo>(</mo>"+a.join("<mo>,</mo>")+"<mo>)</mo></mrow>";
}
namespace {
struct Latex {
    QString text;int i=0,depth=0;
    void space(){while(i<text.size() && text[i].isSpace())++i;}
    bool accept(const QString& s){space();if(text.mid(i,s.size())==s){i+=s.size();return true;}return false;}
    void require(const QString& s){if(!accept(s))throw std::runtime_error(("Expected "+s+" at LaTeX offset "+QString::number(i)).toStdString());}
    YAML::Node op(const QString& name,const std::vector<YAML::Node>& a){YAML::Node n;n["op"]=name.toStdString();for(const auto& v:a)n["args"].push_back(v);return n;}
    YAML::Node expr(){auto n=product();while(true){if(accept("+"))n=op("add",{n,product()});else if(accept("-"))n=op("subtract",{n,product()});else return n;}}
    YAML::Node product(){auto n=atom();while(true){if(accept("\\cdot")||accept("*"))n=op("multiply",{n,atom()});else if(accept("/"))n=op("divide",{n,atom()});else return n;}}
    QString group(){require("{");int start=i;while(i<text.size() && text[i]!='}')++i;if(i>=text.size())throw std::runtime_error("Unclosed LaTeX name");auto s=text.mid(start,i-start);++i;return s;}
    YAML::Node atom(){
        if(++depth>64)throw std::runtime_error("LaTeX nesting exceeds 64");
        auto n=primary();--depth;return n;
    }
    YAML::Node primary(){
        if(accept("-"))return op("negate",{atom()});
        if(accept("(")){auto n=expr();require(")");return n;}
        if(accept("{")){auto n=expr();require("}");return n;}
        if(accept("\\frac")){require("{");auto a=expr();require("}");require("{");auto b=expr();require("}");return op("divide",{a,b});}
        if(accept("\\operatorname")){const auto name=group();require("(");std::vector<YAML::Node> args;args.push_back(expr());while(accept(","))args.push_back(expr());require(")");return op(name,args);}
        YAML::Node n;
        if(accept("\\mathrm")){n["symbol"]=group().toStdString();return n;}
        space();auto match=QRegularExpression("^[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?").match(text.mid(i));
        if(match.hasMatch()){const auto word=match.captured();i+=word.size();double value=word.toDouble();if(!std::isfinite(value))throw std::runtime_error("Non-finite LaTeX literal");n["constant"]=value;return n;}
        match=QRegularExpression("^[A-Za-z_][A-Za-z0-9_.]*").match(text.mid(i));
        if(match.hasMatch()){i+=match.capturedLength();n["symbol"]=match.captured().toStdString();return n;}
        throw std::runtime_error(("Unsupported LaTeX at offset "+QString::number(i)+"; use explicit operatorname, mathrm, frac, +, -, cdot").toStdString());
    }
};
}
YAML::Node equationFromLatex(const QString& text){Latex parser{text};YAML::Node n;n["lhs"]=parser.expr();parser.require("=");n["rhs"]=parser.expr();parser.space();if(parser.i!=text.size())throw std::runtime_error("Unexpected trailing LaTeX input");return n;}
}
