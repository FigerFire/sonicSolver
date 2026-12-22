/// @file
/// @brief 从参数映射及历史文本中取出子块、选项和字段值，供配置解码使用。

#include "private/SF_decodeTools.h"

#include <limits>
#include <optional>
#include <stdexcept>

namespace SF::IOPrivate {

const Parameters* option(const Parameters* block, const char* name) {
    if (!block || !block->is_object()) return nullptr;
    const auto it = block->find(name);
    return it == block->end() ? nullptr : &*it;
}

const Parameters* optionBlock(const Parameters* block, const char* name) {
    const auto* item = option(block, name);
    return item && item->is_object() ? item : nullptr;
}

std::string optionText(const Parameters* block, const char* name) {
    std::string value;
    readOption(block, name, value);
    return value;
}

std::string optionToken(const Parameters* block, const char* name) {
    const auto* item = option(block, name);
    return item && !item->is_object() ? token(*item) : std::string{};
}

bool readFieldValue(const Parameters& value, double& target) {
    if (value.is_number()) {
        target = value.get<double>();
        return true;
    }
    return value.is_string() && valueScalarValue(value.get_ref<const std::string&>(), &target);
}

bool readFieldValue(const Parameters& value, int& target) {
    if (value.is_number()) {
        const auto number = value.get<double>();
        if (!(number >= std::numeric_limits<int>::min()
                && number <= std::numeric_limits<int>::max())) return false;
        target = static_cast<int>(number);
        return true;
    }
    if (!value.is_string()) return false;
    const auto text = valueUnquote(value.get_ref<const std::string&>());
    try {
        target = std::stoi(text);
        return true;
    } catch (const std::logic_error&) {
        return false;
    }
}

bool readFieldValue(const Parameters& value, bool& target) {
    if (value.is_boolean()) {
        target = value.get<bool>();
        return true;
    }
    if (!value.is_string() && !value.is_number_integer()) return false;
    const auto text = token(value);
    const bool truth = valueBoolValue(text, false);
    if (truth != valueBoolValue(text, true)) return false;
    target = truth;
    return true;
}

bool readFieldValue(const Parameters& value, std::string& target) {
    if (!value.is_string()) return false;
    target = valueUnquote(value.get_ref<const std::string&>());
    return !target.empty();
}

bool readFieldValue(const Parameters& value, Vector3& target) {
    if (value.is_array() && value.size() >= 3) {
        double x{}, y{}, z{};
        if (!readFieldValue(value.at(0), x) || !readFieldValue(value.at(1), y)
                || !readFieldValue(value.at(2), z)) return false;
        target = Vector3(x, y, z);
        return true;
    }
    return value.is_string() && valueVectorValue(value.get_ref<const std::string&>(), &target);
}

bool modelEnabled(const Parameters* block, std::initializer_list<const char*> wrappers) {
    if (!block || !block->is_object()) return false;
    std::optional<bool> enabled;
    const auto read = [&](const Parameters& model) {
        if (model.contains("enable"))
            throw std::runtime_error("Optional model uses reserved 'enabled', not 'enable'.");
        const auto* setting = option(&model, "enabled");
        if (!setting) return;
        if (!setting->is_boolean()) throw std::runtime_error("Model enabled must be boolean.");
        const auto selected = setting->get<bool>();
        if (enabled && *enabled != selected)
            throw std::runtime_error("Conflicting explicit model enabled at outer and nested blocks.");
        enabled = selected;
    };
    read(*block);
    for (const auto* name : wrappers)
        if (const auto* nested = optionBlock(block, name)) read(*nested);
    return enabled.value_or(true);
}

std::string token(const Parameters& value) {
    if (value.is_string()) {
        const auto& text = value.get_ref<const std::string&>();
        if (text.find('/') != std::string::npos || text.find(' ') != std::string::npos)
            return "\"" + text + "\"";
        return text;
    }
    if (value.is_array()) {
        std::string text = "(";
        for (const auto& item : value) text += token(item) + " ";
        return text + ")";
    }
    return value.dump();
}

namespace {
const Parameters* findNested(const Parameters* block, const std::string& name, bool onlyObjects) {
    if (!block || !block->is_object()) return nullptr;
    for (const auto& [key, value] : block->items()) {
        if (key == name && (!onlyObjects || value.is_object())) return &value;
        if (const auto* nested = findNested(&value, name, onlyObjects)) return nested;
    }
    return nullptr;
}
} // namespace

const Parameters* legacyValue(const Parameters* block, const std::string& name) {
    const auto* item = findNested(block, name, false);
    return item && !item->is_object() ? item : nullptr;
}

std::string jsonValueAfterKey(const Parameters* block, const std::string& name) {
    const auto* item = legacyValue(block, name);
    return item ? token(*item) : std::string{};
}

const Parameters* jsonBlockAfterKey(const Parameters* block, const std::string& name) {
    return findNested(block, name, true);
}

std::vector<std::pair<std::string, const Parameters*>> jsonChildBlocks(const Parameters* block) {
    std::vector<std::pair<std::string, const Parameters*>> children;
    if (block && block->is_object())
        for (const auto& [name, value] : block->items())
            if (value.is_object()) children.emplace_back(name, &value);
    return children;
}

} // namespace SF::IOPrivate
