"""Write the production file index from Doxygen XML. Run from the repository root."""
from collections import defaultdict
from pathlib import Path
import argparse
import re
import xml.etree.ElementTree as ET


def file_link(path):
    return f"[{path.name}](../{path.as_posix()})"


def collect(xml_dir):
    """Match declarations to definitions by Doxygen source locations, including split implementations."""
    files, names = {}, defaultdict(dict)
    headers, implementations = defaultdict(set), defaultdict(set)
    for xml in sorted(xml_dir.glob("*.xml")):
        if xml.name == "index.xml":
            continue
        node = ET.parse(xml).getroot().find("compounddef")
        if node is None or node.find("location") is None:
            continue
        location = node.find("location")
        path = Path(location.attrib["file"])
        kind = node.get("kind")
        if kind == "file":
            brief = "".join(node.find("briefdescription").itertext())
            files[path] = re.sub(r"\s+", " ", brief).strip()
        elif kind in {"class", "struct", "union"} and path.suffix == ".h" and node.get("prot", "public") == "public":
            names[path][node.findtext("compoundname").split("::")[-1]] = int(location.get("line", 1))
        for member in node.findall("./sectiondef/memberdef"):
            if member.get("prot") != "public" or member.get("kind") not in {"function", "slot", "signal"}:
                continue
            loc = member.find("location")
            if loc is None:
                continue
            decl = Path(loc.get("declfile", loc.attrib["file"]))
            body = Path(loc.get("bodyfile", ""))
            name = member.findtext("name")
            if decl.suffix == ".h" and body.suffix == ".cpp":
                headers[body].add(decl)
                implementations[decl].add(body)
            if kind in {"namespace", "file"} and (decl.suffix == ".h" or name == "main"):
                line = int(loc.get("declline", loc.get("line", 1)))
                names[decl][name] = min(line, names[decl].get(name, line))
    return files, names, headers, implementations


def write_map(xml_dir, output):
    files, names, headers, implementations = collect(xml_dir)
    expected = {p for p in Path("src").rglob("*") if p.suffix in {".h", ".cpp"} and not p.name.startswith("._")}
    if not expected or files.keys() != expected or not all(files.values()):
        raise SystemExit("文件或简介不完整。请从仓库根目录为当前 src 重新生成 Doxygen XML。")
    modules = defaultdict(list)
    for path in sorted(files):
        modules["/".join(path.parts[1:3])].append(path)
    text = [
        "# 生产源码与接口清单", "",
        "按当前源码声明和定义生成。完整函数签名可查[离线接口](../build/api/html/files.html)，物理调用过程见[阅读指南](api.md)。", "",
        f"共 {len(modules)} 个模块、{len(files)} 个文件，其中 {sum(p.suffix == '.h' for p in files)} 个头文件、"
        f"{sum(p.suffix == '.cpp' for p in files)} 个实现文件。接口位置列展示代表性名称和可定位的声明或定义。"
        "实现与声明的对应来自 Doxygen 源位置记录；未配对的记录不能作为死代码证据。", "",
    ]
    for module, paths in modules.items():
        text.extend([f"## {module}", "", "| 文件 | 职责 | 接口位置 |", "| --- | --- | --- |"])
        for path in paths:
            is_header = path.suffix == ".h"
            other = sorted(implementations[path] if is_header else headers[path])
            symbols = sorted(names[path], key=lambda name: (names[path][name], name))[:3]
            parts = []
            if symbols and (is_header or not other):
                parts.append("、".join(f"`{name}`" for name in symbols))
            if other:
                parts.append(("定义见 " if is_header else "声明见 ") + "、".join(map(file_link, other)))
            if not parts:
                parts.append("见本头文件的类型、别名或包含项" if is_header else "未提取到独立头文件声明")
            label = path.relative_to(Path("src") / module)
            brief = files[path].replace("|", r"\|")
            text.append(f"| [{label}](../{path}) | {brief} | {'。'.join(parts)} |")
        text.append("")
    output.write_text("\n".join(text) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xml", type=Path, help="Doxygen XML directory for the current src tree")
    write_map(parser.parse_args().xml, Path("docs/interfaces.md"))
