/// @file
/// @brief 编辑四轴文档并显示编译得到的方程与执行图。

#include "SF_solverWorkspace.h"
#include "SF_formulaView.h"
#include "app/gui/SF_workspaceTheme.h"
#include <QWebEnginePage>
#include <QWebEngineView>
#include <QComboBox>
#include <QListWidget>
#include <QTextBrowser>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QSplitter>
#include <QVBoxLayout>
#include <QLabel>
#include <QSignalBlocker>
#include <QGraphicsView>
#include <QGraphicsScene>
#include <QGraphicsRectItem>
#include <QInputDialog>
#include <QLineEdit>
#include <QMessageBox>
#include <yaml-cpp/yaml.h>
namespace SF::GUI {
namespace {
// This is a display projection of WHAT, never an executable formula parser.
QString math(const System::FormulaExpr& e) {
    using K=System::FormulaExpr::Kind;
    if(e.kind()==K::Symbol)return QString::fromStdString(e.name()).toHtmlEscaped();
    if(e.kind()==K::Constant)return QString::number(e.constant());
    QStringList a;for(const auto& c:e.arguments())a<<math(c);
    if(a.size()==2) {
        if(e.kind()==K::Add)return "("+a[0]+" + "+a[1]+")";
        if(e.kind()==K::Subtract)return "("+a[0]+" − "+a[1]+")";
        if(e.kind()==K::Multiply)return "("+a[0]+" "+a[1]+")";
        if(e.kind()==K::Divide)return "("+a[0]+") / ("+a[1]+")";
    }
    if(e.kind()==K::Negate)return "−("+a.value(0)+")";
    using O=Math::Op;
    if(e.operation()==O::Ddt)return "∂("+a.value(0)+") / ∂t";
    if(e.operation()==O::Grad)return "∇("+a.value(0)+")";
    if(e.operation()==O::Div)return "∇·("+a.join(" ")+")";
    if(e.operation()==O::Laplacian)return "∇²("+a.value(0)+")";
    return QString::fromStdString(e.name()).toHtmlEscaped()+"("+a.join(", ")+")";
}
}
SolverWorkspace::SolverWorkspace(QWidget* parent):WorkspacePage(WorkspaceKind::Solver, "Solver", parent) {
    const QColor canvas(QString::fromLatin1(workspaceBackground));
    setAutoFillBackground(true);
    auto colours = palette();
    colours.setColor(QPalette::Window, canvas);
    colours.setColor(QPalette::Base, canvas);
    setPalette(colours);
    auto* layout=new QVBoxLayout(this);
    axis_=new QComboBox(this);axis_->addItems({"Equation / WHAT","Numerics / WHICH","Algorithm / HOW","State / STATE"});
    layout->addWidget(axis_);
    auto* splitter=new QSplitter(this);
    equationsList_=new QListWidget(splitter);equationsList_->setMaximumWidth(260);
    auto* body=new QWidget(splitter);auto* content=new QVBoxLayout(body);
    mathView_=new QWebEngineView(body);mathView_->page()->setBackgroundColor(canvas);mathView_->setMinimumHeight(140);content->addWidget(mathView_,2);
    latex_=new QPlainTextEdit(body);latex_->setMaximumHeight(100);content->addWidget(latex_);
    applyLatex_=new QPushButton("将 LaTeX 写入已声明的自定义 WHAT",body);content->addWidget(applyLatex_);
    connect(applyLatex_,&QPushButton::clicked,this,[this]{
        if(locked_ || axis_->currentIndex()!=0 || equationsList_->currentRow()<0 || document_->currentIndex()<0)return;
        try {
            const auto id=equations_[equationsList_->currentRow()].id;
            auto n=YAML::Load(editor_->toPlainText().toStdString());
            if(!n["add"] || !n["add"][id])throw std::runtime_error("当前生产 reader 仅支持编辑显式 add 的自定义方程；内置公式 replace 尚未接通。请使用已有原生 WHAT 声明，不伪造预制替换。");
            auto replacement=equationFromLatex(latex_->toPlainText());
            const auto preserve=[&](const auto& self,const YAML::Node& old,YAML::Node value)->void {
                if(old["constant"] && value["constant"] && old["dimensions"])value["dimensions"]=YAML::Clone(old["dimensions"]);
                if(old["op"] && value["op"] && old["op"].Scalar()==value["op"].Scalar()) {
                    if(old["occurrence"])value["occurrence"]=YAML::Clone(old["occurrence"]);
                    if(old["args"].size()==value["args"].size())for(std::size_t k=0;k<old["args"].size();++k)self(self,old["args"][k],value["args"][k]);
                }
            };
            preserve(preserve,n["add"][id]["lhs"],replacement["lhs"]);
            preserve(preserve,n["add"][id]["rhs"],replacement["rhs"]);
            n["add"][id]=replacement;
            emit documentEdited(document_->currentData().toInt(),0,QString::fromStdString(YAML::Dump(n)));
        }catch(const std::exception& e){QMessageBox::warning(this,"LaTeX / WHAT",e.what());}
    });
    formula_=new QTextBrowser(body);content->addWidget(formula_,2);
    graph_=new QGraphicsView(body);graph_->setScene(new QGraphicsScene(graph_));graph_->setBackgroundBrush(canvas);graph_->setMinimumHeight(240);content->addWidget(graph_,3);
    connect_=new QPushButton("连线：选中步骤 → 同作用域目标",body);content->addWidget(connect_);
    connect(connect_,&QPushButton::clicked,this,&SolverWorkspace::connectBefore);
    document_=new QComboBox(body);content->addWidget(document_);
    editor_=new QPlainTextEdit(body);editor_->setPlaceholderText("选择已注册文档；修改经生产 reader/compiler 验证后保存。");content->addWidget(editor_,2);
    save_=new QPushButton("应用原生声明",body);content->addWidget(save_);
    splitter->addWidget(equationsList_);splitter->addWidget(body);splitter->setStretchFactor(1,1);layout->addWidget(splitter);
    connect(axis_,qOverload<int>(&QComboBox::currentIndexChanged),this,[this]{refresh();});
    connect(equationsList_,&QListWidget::currentRowChanged,this,[this](int row){
        if(axis_->currentIndex()>1 || row<0 || row>=int(equations_.size()))return;
        const auto& e=equations_[row];
        latex_->setPlainText(formulaLatex(e.lhs)+" = "+formulaLatex(e.rhs));
        mathView_->setHtml("<!doctype html><meta charset='utf-8'><style>body{font-family:serif;margin:30px;background:"+QString::fromLatin1(workspaceBackground)+"}math{font-size:27px}</style><math xmlns='http://www.w3.org/1998/Math/MathML' display='block'>"+formulaMathML(e.lhs)+"<mo>=</mo>"+formulaMathML(e.rhs)+"</math>");
        formula_->setHtml("<h2>"+QString::fromStdString(e.id).toHtmlEscaped()+"</h2><p style='font-family:serif;font-size:24pt'>"+math(e.lhs)+" = "+math(e.rhs)+"</p><pre>"+QString::fromStdString(System::formulaText(e)).toHtmlEscaped()+"</pre>"+(axis_->currentIndex()==1?"<p>WHAT 只读；下方仅编辑 WHICH 文档。按实际方程/调用/算子引用选择离散。</p>":""));
    });
    connect(document_,qOverload<int>(&QComboBox::currentIndexChanged),this,[this]{selectDocument();});
    connect(save_,&QPushButton::clicked,this,[this]{const int i=document_->currentData().toInt();if(!locked_ && document_->currentIndex()>=0)emit documentEdited(i,0,editor_->toPlainText());});
}
bool SolverWorkspace::showsModule(const ProjectModule&, const ConfigEntry* header) const
{
    return header && header->section == "solver";
}

bool SolverWorkspace::editDocument(int, int, const ConfigDocument&)
{
    QMessageBox::information(this, "Solver", locked_
        ? QStringLiteral("预制模式已锁定 Solver。")
        : QStringLiteral("在中央四轴编辑区选择对应文档。"));
    return true;
}

void SolverWorkspace::setDocuments(const QVector<ConfigDocument>& d){documents_=d;equations_.clear();how_={};explanation_.clear();stateText_.clear();mathView_->setHtml(QString());latex_->clear();refresh();}
void SolverWorkspace::setLocked(bool value){locked_=value;latex_->setReadOnly(value || axis_->currentIndex()!=0);applyLatex_->setEnabled(!value && axis_->currentIndex()==0);editor_->setReadOnly(value);save_->setEnabled(!value && document_->count());connect_->setEnabled(!value);}
void SolverWorkspace::setInspection(const ::SF::Application::CaseInspection& i){
    how_=i.system.solvePlan.sourceProgram.root;
    equations_=i.system.executableSystem.registry.entries();
    explanation_=QString::fromStdString(::SF::Application::describeCase(i));
    QStringList state;for(const auto& s:i.system.executableSystem.state.symbols())state<<(QString::fromStdString(s.id)+"  | components="+QString::number(s.components)+"  | "+(i.system.executableSystem.state.isSolution(s.id)?"solution":"auxiliary")+"  | storage="+QString::fromStdString(s.storageKey));
    stateText_=state.join("\n");refresh();
}
void SolverWorkspace::selectDocument(){
    const int i=document_->currentData().toInt();editor_->setPlainText(document_->currentIndex()>=0?documents_.at(i).entries().front().value:QString());
    save_->setEnabled(!locked_ && document_->currentIndex()>=0);
    refreshGraph();
}
void SolverWorkspace::refresh(){
    const int axis=axis_->currentIndex();
    formula_->setVisible(axis==3);
    mathView_->setVisible(axis<2);latex_->setVisible(axis<2);applyLatex_->setVisible(axis==0);
    graph_->setVisible(axis==2);connect_->setVisible(axis==2);
    const QSignalBlocker block(document_);document_->clear();
    for(int i=0;i<documents_.size();++i){const auto& e=documents_[i].entries().front();if(e.section!="solver")continue;
        const QString role=e.sectionLabel;
        if((axis==0 && (role=="equations" || role=="equationRegistry")) || (axis==1 && role=="numerics") || (axis==2 && (role=="algorithm" || role=="execution")) || (axis==3 && role=="state"))document_->addItem(documents_[i].fileName(),i);
    }
    equationsList_->clear();equationsList_->setVisible(axis<2);
    if(axis<2){for(const auto& e:equations_)equationsList_->addItem(QString::fromStdString(e.id));if(!equations_.empty())equationsList_->setCurrentRow(0);else formula_->setPlainText("当前尚无可展示的编译方程。");}
    else formula_->setPlainText(axis==2?explanation_:stateText_);
    selectDocument();setLocked(locked_);
}
void SolverWorkspace::refreshGraph(){
    auto* scene=graph_->scene();scene->clear();
    if(axis_->currentIndex()!=2)return;
    int row=0;
    const auto draw=[&](const auto& self,const System::ExecutionScope& scope,int depth)->QPointF{
        const QPointF p(30+depth*210,25+row++*85);
        auto* box=scene->addRect(QRectF(QPointF(0,0),QSizeF(190,60)),QPen(QColor("#526b83")),QBrush(QColor("#edf3f9")));
        box->setPos(p);
        box->setFlag(QGraphicsItem::ItemIsSelectable);
        QString label=QString::fromStdString(scope.id);
        if(!scope.step.equation.empty())label+="\n"+QString::fromStdString(scope.step.equation)+" → "+QString::fromStdString(scope.step.target.symbol);
        else label+="\n"+QString::fromLatin1(System::toString(scope.kind));
        auto* text=scene->addText(label);text->setTextWidth(185);text->setPos(p);text->setParentItem(box);text->setPos(4,3);
        box->setData(0,QString::fromStdString(scope.id));
        QPointF previous;
        for(const auto& child:scope.children){const auto next=self(self,child,depth+1);scene->addLine(QLineF(p+QPointF(190,30),next+QPointF(0,30)),QPen(QColor("#99aabd")));if(!previous.isNull()){scene->addLine(QLineF(previous+QPointF(95,60),next+QPointF(95,0)));scene->addText("▼")->setPos(next+QPointF(85,-20));}previous=next;}
        return p;
    };
    draw(draw,how_,0);scene->setSceneRect(scene->itemsBoundingRect().adjusted(-20,-20,20,20));
}
void SolverWorkspace::connectBefore(){
    if(locked_)return;
    const auto selected=graph_->scene()->selectedItems();
    if(selected.size()!=1){QMessageBox::information(this,"HOW","先选中一个有显式 id 的步骤。");return;}
    const auto source=selected.front()->data(0).toString();if(source.isEmpty())return;
    bool ok=false;const auto target=QInputDialog::getText(this,"HOW 方向","目标步骤 id（在同一作用域内，源步骤移至目标之前）",QLineEdit::Normal,{},&ok);
    if(!ok || target.isEmpty() || source==target)return;
    try{
        if(document_->currentIndex()<0 || documents_[document_->currentData().toInt()].entries().front().sectionLabel!="execution")throw std::runtime_error("先选择已注册的显式 execution 文档；预制算法只读。源码 HOW 与编译图之间不自动反推。");
        auto n=YAML::Load(editor_->toPlainText().toStdString());bool changed=false;
        const auto reorder=[&](const auto& self,YAML::Node node)->void{
            auto list=node.IsSequence()?node:node["children"];
            if(!list || !list.IsSequence())return;
            int from=-1,to=-1;
            for(int i=0;i<int(list.size());++i){if(list[i].IsMap() && list[i]["id"]){const auto id=list[i]["id"].as<std::string>();if(id==source.toStdString())from=i;if(id==target.toStdString())to=i;}}
            if(from>=0 && to>=0){
                for(auto item:list)if(item.IsMap() && item["order"])throw std::runtime_error("该作用域含显式 order；请先在原生 HOW 明确排序，不覆盖已有 order。");
                YAML::Node replacement(YAML::NodeType::Sequence);for(int i=0;i<int(list.size());++i){if(i==to)replacement.push_back(YAML::Clone(list[from]));if(i!=from)replacement.push_back(YAML::Clone(list[i]));}
                if(node.IsSequence())node=replacement;else node["children"]=replacement;changed=true;return;
            }
            for(auto item:list)if(item.IsMap() && !changed)self(self,item);
        };
        reorder(reorder,n["root"]);if(!changed)throw std::runtime_error("两个步骤必须有唯一 id 且属于同一作用域；不跨越 Push/Loop/While 边界。");
        emit documentEdited(document_->currentData().toInt(),0,QString::fromStdString(YAML::Dump(n)));
    }catch(const std::exception& e){QMessageBox::warning(this,"HOW",e.what());}
}

}
