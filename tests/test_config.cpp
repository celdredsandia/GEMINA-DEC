#include <gtest/gtest.h>

#include "gemina/core/config.hpp"
#include "gemina/core/registry.hpp"

using gemina::Config;
using gemina::ConfigError;

TEST(Config, ReadsValuesWithDefaults)
{
    const auto c = Config::load_string("a: 1\nb: {c: 2.5, d: hello}\nlist: [1, 2, 3]\n");
    EXPECT_EQ(c.get<int>("a"), 1);
    EXPECT_DOUBLE_EQ(c.child("b").get<double>("c"), 2.5);
    EXPECT_EQ(c.child("b").get<std::string>("d"), "hello");
    EXPECT_EQ(c.get<int>("missing", 7), 7);
    EXPECT_FALSE(c.get_optional<int>("missing").has_value());
    EXPECT_EQ(c.child("list").size(), 3u);
    EXPECT_EQ(c.child("list").at(2).as<int>(), 3);
    EXPECT_EQ(c.child("b").child("d").path(), "b.d");
}

TEST(Config, MissingKeysAndBadTypesNameThePath)
{
    const auto c = Config::load_string("mesh: {cells: [8, x]}\n");
    try {
        (void)c.child("mesh").child("lengths");
        FAIL() << "expected ConfigError";
    } catch (const ConfigError& e) {
        EXPECT_NE(std::string(e.what()).find("mesh.lengths"), std::string::npos) << e.what();
    }
    try {
        (void)c.child("mesh").child("cells").at(1).as<int>();
        FAIL() << "expected ConfigError";
    } catch (const ConfigError& e) {
        EXPECT_NE(std::string(e.what()).find("mesh.cells[1]"), std::string::npos) << e.what();
    }
}

TEST(Config, ExpectKeysRejectsUnknownKeys)
{
    const auto c = Config::load_string("dim: 2\ncels: [4, 4]\n");
    EXPECT_THROW(c.expect_keys({"dim", "cells"}), ConfigError);
    EXPECT_NO_THROW(c.expect_keys({"dim", "cels"}));
    // A null value counts as absent, so a sweep can drop a block it does not need.
    const auto n = Config::load_string("dim: 2\nenergy-conserving: null\n");
    EXPECT_NO_THROW(n.expect_keys({"dim"}));
}

TEST(Config, RecordsTheDefaultsItApplies)
{
    Config::clear_defaults_used();
    const auto c = Config::load_string("model: {brackets: [{type: a}, {type: b, order: 4}]}\n");
    const auto b0 = c.child("model").child("brackets").at(0);
    const auto b1 = c.child("model").child("brackets").at(1);
    EXPECT_EQ(b0.get<int>("order", 2), 2);
    EXPECT_EQ(b1.get<int>("order", 2), 4);           // given: not a default
    EXPECT_EQ(b0.get<int>("order", 3), 3);           // read again: recorded once, first value kept
    EXPECT_EQ(b0.child_or_empty("transport").get<std::string>("reconstruction", "upwind"), "upwind");
    b0.note_default("switch", std::string("sign"));
    const auto d = Config::defaults_used();
    ASSERT_EQ(d.size(), 3u);
    EXPECT_EQ(d[0].first, "model.brackets[0].order");
    EXPECT_EQ(d[0].second.as<int>(), 2);
    EXPECT_EQ(d[1].first, "model.brackets[0].transport.reconstruction");
    EXPECT_EQ(d[1].second.as<std::string>(), "upwind");
    EXPECT_EQ(d[2].first, "model.brackets[0].switch");
    Config::clear_defaults_used();
    EXPECT_TRUE(Config::defaults_used().empty());
}

TEST(Config, SetOverridesAndCreatesNestedKeys)
{
    auto c = Config::load_string("mesh: {cells: [8, 8]}\ntimestepping: {method: ssprk3}\n");
    c.set("mesh.cells", "[16, 16]");
    c.set("timestepping.ssprk3.unused", "1");
    c.set("output.directory", "out");
    EXPECT_EQ(c.child("mesh").child("cells").at(0).as<int>(), 16);
    EXPECT_EQ(c.child("timestepping").child("ssprk3").get<int>("unused"), 1);
    EXPECT_EQ(c.child("output").get<std::string>("directory"), "out");
}

TEST(Config, CloneIsDeep)
{
    auto a = Config::load_string("x: {y: 1}\n");
    auto b = a.clone();
    b.set("x.y", "2");
    EXPECT_EQ(a.child("x").get<int>("y"), 1);
    EXPECT_EQ(b.child("x").get<int>("y"), 2);
}

namespace {
struct Thing {
    virtual ~Thing() = default;
    virtual int value() const = 0;
};
struct Seven final : Thing {
    int value() const override { return 7; }
};
using ThingRegistry = gemina::Registry<Thing>;
} // namespace

TEST(Registry, CreatesByNameAndListsKnownNamesOnError)
{
    auto& reg = ThingRegistry::instance();
    reg.add("seven", [] { return std::make_unique<Seven>(); }, "returns 7");
    EXPECT_TRUE(reg.contains("seven"));
    EXPECT_EQ(reg.create("seven", "thing")->value(), 7);
    try {
        (void)reg.create("eight", "model.type");
        FAIL() << "expected ConfigError";
    } catch (const ConfigError& e) {
        const std::string what = e.what();
        EXPECT_NE(what.find("model.type"), std::string::npos) << what;
        EXPECT_NE(what.find("seven"), std::string::npos) << what;
    }
}
