#include "gemina/core/config.hpp"

#include <algorithm>
#include <sstream>

namespace gemina {

Config::Config() : node_(YAML::Node(YAML::NodeType::Null)) {}

Config::Config(YAML::Node node, std::string path) : node_(std::move(node)), path_(std::move(path)) {}

Config Config::load_file(const std::string& path)
{
    try {
        return Config(YAML::LoadFile(path), "");
    } catch (const YAML::BadFile&) {
        throw ConfigError("", "cannot open configuration file '" + path + "'");
    } catch (const YAML::Exception& e) {
        throw ConfigError("", "invalid YAML in '" + path + "': " + e.what());
    }
}

Config Config::load_string(const std::string& text)
{
    try {
        return Config(YAML::Load(text), "");
    } catch (const YAML::Exception& e) {
        throw ConfigError("", std::string("invalid YAML: ") + e.what());
    }
}

bool Config::has(const std::string& key) const
{
    return node_.IsMap() && node_[key].IsDefined();
}

bool Config::is_null() const { return !node_.IsDefined() || node_.IsNull(); }
bool Config::is_sequence() const { return node_.IsSequence(); }
bool Config::is_map() const { return node_.IsMap(); }
std::size_t Config::size() const { return node_.size(); }

std::string Config::child_path(const std::string& key) const
{
    return path_.empty() ? key : path_ + "." + key;
}

Config Config::child(const std::string& key) const
{
    if (!has(key)) throw ConfigError(child_path(key), "required key is missing");
    return Config(node_[key], child_path(key));
}

Config Config::child_or_empty(const std::string& key) const
{
    if (!has(key)) return Config(YAML::Node(YAML::NodeType::Null), child_path(key));
    return Config(node_[key], child_path(key));
}

Config Config::at(std::size_t i) const
{
    if (!node_.IsSequence()) throw ConfigError(path_, "expected a list");
    if (i >= node_.size()) throw ConfigError(path_, "index " + std::to_string(i) + " out of range");
    return Config(node_[i], path_ + "[" + std::to_string(i) + "]");
}

std::vector<std::string> Config::keys() const
{
    if (is_null()) return {};
    if (!node_.IsMap()) throw ConfigError(path_, "expected a map");
    std::vector<std::string> out;
    for (const auto& kv : node_) out.push_back(kv.first.as<std::string>());
    return out;
}

void Config::expect_keys(std::initializer_list<std::string> allowed) const
{
    expect_keys(std::vector<std::string>(allowed));
}

void Config::expect_keys(const std::vector<std::string>& allowed) const
{
    if (is_null()) return;
    if (!node_.IsMap()) throw ConfigError(path_, "expected a map");
    for (const auto& key : keys()) {
        if (node_[key].IsNull()) continue; // a null value counts as absent
        if (std::find(allowed.begin(), allowed.end(), key) == allowed.end()) {
            std::string list;
            for (const auto& a : allowed) list += (list.empty() ? "" : ", ") + a;
            throw ConfigError(child_path(key), "unknown key (allowed: " + list + ")");
        }
    }
}

void Config::set(const std::string& dotted_key, const std::string& value)
{
    YAML::Node parsed;
    try {
        parsed = YAML::Load(value);
    } catch (const YAML::Exception& e) {
        throw ConfigError(child_path(dotted_key), std::string("invalid YAML value: ") + e.what());
    }
    std::vector<std::string> parts;
    std::stringstream ss(dotted_key);
    for (std::string part; std::getline(ss, part, '.');) {
        if (part.empty()) throw ConfigError(dotted_key, "empty component in dotted key");
        parts.push_back(part);
    }
    if (parts.empty()) throw ConfigError(dotted_key, "empty key");
    // yaml-cpp nodes are handles: walking with operator[] on non-const nodes
    // creates missing maps in place.
    YAML::Node cur = node_;
    for (std::size_t i = 0; i + 1 < parts.size(); ++i) {
        YAML::Node next = cur[parts[i]];
        if (!next.IsDefined() || next.IsNull() || !next.IsMap()) {
            cur[parts[i]] = YAML::Node(YAML::NodeType::Map);
            next = cur[parts[i]];
        }
        cur.reset(next);
    }
    cur[parts.back()] = parsed;
}

std::string Config::dump() const
{
    YAML::Emitter out;
    out << node_;
    return out.c_str();
}

namespace {

std::vector<std::pair<std::string, YAML::Node>>& default_record()
{
    static std::vector<std::pair<std::string, YAML::Node>> record;
    return record;
}

} // namespace

void Config::record_default(const std::string& path, const YAML::Node& value)
{
    auto& r = default_record();
    for (const auto& [p, v] : r)
        if (p == path) return;
    r.emplace_back(path, YAML::Clone(value));
}

std::vector<std::pair<std::string, YAML::Node>> Config::defaults_used() { return default_record(); }

void Config::clear_defaults_used() { default_record().clear(); }

Config Config::clone() const { return Config(YAML::Clone(node_), path_); }

std::string Config::scalar_text() const
{
    if (node_.IsScalar()) return node_.Scalar();
    return dump();
}

} // namespace gemina
