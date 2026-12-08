#pragma once
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace mjson {

struct Value {
    enum Type { Null, Bool, Number, String, Array, Object } type = Null;
    bool b = false;
    double num = 0.0;
    std::string str;
    std::vector<Value> arr;
    std::map<std::string, Value> obj;

    bool is_null() const { return type == Null; }
    bool is_number() const { return type == Number; }
    bool is_string() const { return type == String; }
    bool is_array() const { return type == Array; }
    bool is_object() const { return type == Object; }
    bool has(const std::string& k) const { return type == Object && obj.count(k) > 0; }
    const Value& at(const std::string& k) const {
        auto it = obj.find(k);
        if (it == obj.end()) throw std::runtime_error("Missing key: " + k);
        return it->second;
    }
};

class Parser {
    const std::string& s;
    size_t pos = 0;

    void skip_ws() {
        while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
    }

    char peek() {
        skip_ws();
        if (pos >= s.size()) throw std::runtime_error("Unexpected EOF");
        return s[pos];
    }

    std::string parse_string() {
        if (s[pos] != '"') throw std::runtime_error("Expected '\"'");
        ++pos;
        std::string out;
        while (pos < s.size()) {
            char c = s[pos++];
            if (c == '"') return out;
            if (c == '\\') {
                if (pos >= s.size()) throw std::runtime_error("Bad escape");
                char e = s[pos++];
                switch (e) {
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case '/': out.push_back('/'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case 'n': out.push_back('\n'); break;
                    case 'r': out.push_back('\r'); break;
                    case 't': out.push_back('\t'); break;
                    default: out.push_back(e); break;
                }
            } else {
                out.push_back(c);
            }
        }
        throw std::runtime_error("Unterminated string");
    }

    double parse_number() {
        const char* start = s.c_str() + pos;
        char* end = nullptr;
        double val = std::strtod(start, &end);
        if (end == start) throw std::runtime_error("Invalid number");
        pos = static_cast<size_t>(end - s.c_str());
        return val;
    }

public:
    explicit Parser(const std::string& str) : s(str) {}

    Value parse_value() {
        char c = peek();
        Value v;
        if (c == '"') {
            v.type = Value::String;
            v.str = parse_string();
        } else if (c == '{') {
            v.type = Value::Object;
            ++pos;
            if (peek() == '}') { ++pos; return v; }
            while (true) {
                skip_ws();
                std::string k = parse_string();
                if (peek() != ':') throw std::runtime_error("Expected ':'");
                ++pos;
                v.obj[std::move(k)] = parse_value();
                char nxt = peek();
                if (nxt == ',') { ++pos; continue; }
                if (nxt == '}') { ++pos; break; }
                throw std::runtime_error("Expected ',' or '}'");
            }
        } else if (c == '[') {
            v.type = Value::Array;
            ++pos;
            if (peek() == ']') { ++pos; return v; }
            while (true) {
                v.arr.push_back(parse_value());
                char nxt = peek();
                if (nxt == ',') { ++pos; continue; }
                if (nxt == ']') { ++pos; break; }
                throw std::runtime_error("Expected ',' or ']'");
            }
        } else if (c == 't') {
            if (s.compare(pos, 4, "true") != 0) throw std::runtime_error("Invalid token");
            pos += 4; v.type = Value::Bool; v.b = true;
        } else if (c == 'f') {
            if (s.compare(pos, 5, "false") != 0) throw std::runtime_error("Invalid token");
            pos += 5; v.type = Value::Bool; v.b = false;
        } else if (c == 'n') {
            if (s.compare(pos, 4, "null") != 0) throw std::runtime_error("Invalid token");
            pos += 4; v.type = Value::Null;
        } else {
            v.type = Value::Number;
            v.num = parse_number();
        }
        return v;
    }
};

inline Value parse(const std::string& text) {
    Parser p(text);
    return p.parse_value();
}

}  // namespace mjson
