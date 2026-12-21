#include "babelsim/config.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <set>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace babelsim {

Parameters::Parameters(const std::filesystem::path& path)
    : m_path(path), m_lines(readConfigLines(path)), m_used(m_lines.size(), false) {
    std::set<std::string> keys;
    for (const auto& line : m_lines) {
        if (!keys.insert(line.tokens.front()).second)
            invalid(line, "duplicate entry");
    }
}

void Parameters::invalid(const ConfigLine& line, const std::string& message) const {
    throw std::runtime_error(m_path.string() + ":" + std::to_string(line.number) + ": " +
                             line.tokens.front() + ": " + message);
}

bool Parameters::contains(const std::string& key) const {
    for (const ConfigLine& line : m_lines)
        if (line.tokens.front() == key)
            return true;
    return false;
}

ParameterInfo Parameters::inspect(const std::string& key) const {
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        if (m_lines[i].tokens.front() == key)
            return {true, m_used[i], m_lines[i].number};
    }
    return {};
}

std::string Parameters::word(const std::string& key) const {
    const ConfigLine& line = entry(key);
    if (line.tokens.size() != 2 || line.tokens[1].empty())
        invalid(line, "expected one word");
    return line.tokens[1];
}

std::string Parameters::word(const std::string& key, const std::string& fallback) const {
    if (fallback.empty())
        throw std::invalid_argument("invalid nonempty fallback for " + key);
    return contains(key) ? word(key) : fallback;
}

bool Parameters::boolean(const std::string& key) const {
    const std::string value = word(key);
    std::string lower;
    lower.reserve(value.size());
    for (const unsigned char character : value)
        lower.push_back(static_cast<char>(std::tolower(character)));
    if (lower == "true" || lower == "yes" || lower == "on" || lower == "1")
        return true;
    if (lower == "false" || lower == "no" || lower == "off" || lower == "0")
        return false;
    invalid(entry(key), "expected true/false, yes/no, or on/off");
}

bool Parameters::boolean(const std::string& key, bool fallback) const {
    return contains(key) ? boolean(key) : fallback;
}

const ConfigLine& Parameters::entry(const std::string& key) const {
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        if (m_lines[i].tokens.front() == key) {
            m_used[i] = true;
            return m_lines[i];
        }
    }
    throw std::runtime_error(m_path.string() + ": missing entry " + key);
}

double Parameters::number(const std::string& key) const {
    const ConfigLine& line = entry(key);
    if (line.tokens.size() != 2)
        invalid(line, "expected one number");
    try {
        std::size_t consumed = 0;
        const double value = std::stod(line.tokens[1], &consumed);
        if (consumed == line.tokens[1].size() && std::isfinite(value))
            return value;
    } catch (const std::exception&) {
    }
    invalid(line, "expected a finite number");
}

double Parameters::number(const std::string& key, double fallback) const {
    if (contains(key))
        return number(key);
    if (!std::isfinite(fallback))
        throw std::invalid_argument("invalid finite fallback for " + key);
    return fallback;
}

double Parameters::positive(const std::string& key) const {
    const double value = number(key);
    if (!(value > 0.0))
        invalid(entry(key), "must be positive");
    return value;
}

double Parameters::positive(const std::string& key, double fallback) const {
    const double value = number(key, fallback);
    if (!(value > 0) || !std::isfinite(value)) {
        if (contains(key))
            invalid(entry(key), "must be positive and finite");
        throw std::invalid_argument("invalid positive fallback for " + key);
    }
    return value;
}
double Parameters::fraction(const std::string& key, double fallback) const {
    const double value = positive(key, fallback);
    if (value > 1) {
        if (contains(key))
            invalid(entry(key), "must be in (0, 1]");
        throw std::invalid_argument("invalid fraction fallback for " + key);
    }
    return value;
}
int Parameters::integer(const std::string& key, int fallback, int minimum, int maximum) const {
    const int value = integer(key, fallback);
    if (minimum > maximum || value < minimum || value > maximum) {
        if (contains(key))
            invalid(entry(key), "integer outside allowed range");
        throw std::invalid_argument("invalid integer fallback/range for " + key);
    }
    return value;
}

double Parameters::nonnegative(const std::string& key) const {
    const double value = number(key);
    if (value < 0.0)
        invalid(entry(key), "must be nonnegative");
    return value;
}

double Parameters::nonnegative(const std::string& key, double fallback) const {
    const double value = number(key, fallback);
    if (value < 0.0 || !std::isfinite(value)) {
        if (contains(key))
            invalid(entry(key), "must be nonnegative and finite");
        throw std::invalid_argument("invalid nonnegative fallback for " + key);
    }
    return value;
}

int Parameters::integer(const std::string& key, int fallback) const {
    if (!contains(key))
        return fallback;
    const double value = number(key);
    if (std::trunc(value) != value || value < std::numeric_limits<int>::min() ||
        value > std::numeric_limits<int>::max())
        invalid(entry(key), "expected an integer");
    return static_cast<int>(value);
}

int Parameters::integer(const std::string& key) const {
    const double value = number(key);
    if (std::trunc(value) != value || value < std::numeric_limits<int>::min() ||
        value > std::numeric_limits<int>::max())
        invalid(entry(key), "expected an integer");
    return static_cast<int>(value);
}

std::vector<double> Parameters::array(const std::string& key) const {
    const auto& line=entry(key);
    if (line.tokens.size()<4 || line.tokens[1]!="(" || line.tokens.back()!=")")
        invalid(line,"expected a nonempty numeric list in parentheses");
    std::vector<double> values;
    for (std::size_t i=2;i+1<line.tokens.size();++i) {
        std::size_t n=0;
        double v=0;
        try { v=std::stod(line.tokens[i],&n); } catch (const std::exception&) { invalid(line,"invalid array component"); }
        if (!std::isfinite(v) || n!=line.tokens[i].size()) invalid(line,"expected a finite array component");
        values.push_back(v);
    }
    return values;
}
Vec3 Parameters::vector(const std::string& key) const {
    const auto a=array(key);
    if (a.size()!=3) invalid(entry(key),"expected three vector components");
    return {a[0],a[1],a[2]};
}
Tensor3 Parameters::tensor(const std::string& key) const {
    const auto a=array(key);
    if (a.size()!=9) invalid(entry(key),"expected nine tensor components in row order");
    Tensor3 t;
    for (int i=0;i<9;++i) t[i/3][i%3]=a[i];
    return t;
}
NumericTable Parameters::table(const std::string& key) const {
    return NumericTable(m_path.parent_path()/word(key));
}
NumericTable::NumericTable(const std::filesystem::path& path):path_(path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open table "+path.string());
    std::string line;
    int row=0;
    bool header=false;
    while (std::getline(input,line)) {
        ++row;
        line=line.substr(0,line.find('#'));
        auto first=line.find_first_not_of(" \t\r");
        if (first==std::string::npos) continue;
        auto fail=[&]{throw std::runtime_error(path.string()+":"+std::to_string(row)+
            ": expected increasing coordinates and consistent finite numeric columns");};
        if (coordinates_.empty() && !header && (line.compare(first,5,"time,")==0 || line.compare(first,10,"global_id,")==0)) {
            header=true;
            continue;
        }
        if (line.back()==',') fail();
        std::istringstream stream(line);
        std::string token;
        std::vector<double> rowValues;
        while (std::getline(stream,token,',')) {
            double v;
            std::istringstream cell(token);
            std::string extra;
            if (!(cell>>v) || (cell>>extra) || !std::isfinite(v)) fail();
            rowValues.push_back(v);
        }
        if (rowValues.size()<2 || (columns_ && rowValues.size()!=columns_+1) ||
            (!coordinates_.empty() && coordinates_.back()>=rowValues.front())) fail();
        columns_=rowValues.size()-1;
        coordinates_.push_back(rowValues[0]);
        values_.insert(values_.end(),rowValues.begin()+1,rowValues.end());
    }
    if (coordinates_.empty() || input.bad()) throw std::runtime_error("empty or unreadable table "+path.string());
}
double NumericTable::operator()(double x,std::size_t col) const {
    if (!std::isfinite(x) || col>=columns_) throw std::invalid_argument("invalid table coordinate or column");
    auto value=[&](std::size_t i){return values_[i*columns_+col];};
    const auto hi=std::lower_bound(coordinates_.begin(),coordinates_.end(),x);
    if (hi==coordinates_.end()) return value(coordinates_.size()-1);
    const auto i=static_cast<std::size_t>(hi-coordinates_.begin());
    if (!i || *hi==x) return value(i);
    const double weight=(x-coordinates_[i-1])/(*hi-coordinates_[i-1]);
    return (1-weight)*value(i-1)+weight*value(i);
}

void Parameters::requireAllUsed() const {
    for (std::size_t i = 0; i < m_lines.size(); ++i) {
        if (!m_used[i])
            invalid(m_lines[i], "unused or unknown entry");
    }
}

// One entry per line. A block is just a dotted prefix, so duplicates and
// diagnostics have the same meaning for either spelling.
std::vector<ConfigLine> readConfigLines(const std::filesystem::path& path) {
    const auto tokens = readConfigTokens(path);
    std::vector<ConfigLine> lines;
    std::vector<std::pair<std::string, std::size_t>> scopes;
    const auto error = [&](std::size_t line, const std::string& message) {
        throw std::runtime_error(path.string() + ":" + std::to_string(line) + ": " + message);
    };
    std::size_t i = 0;
    while (i < tokens.size()) {
        const auto first = tokens[i++];
        if (first.text == "}") {
            if (scopes.empty()) error(first.line, "unmatched closing brace");
            if (lines.size() == scopes.back().second)
                error(first.line, "empty block " + scopes.back().first);
            scopes.pop_back();
            continue;
        }
        if (first.text == "{" || first.text == "(" || first.text == ")")
            error(first.line, "expected a setting or block name");
        const std::string prefix = scopes.empty() ? "" : scopes.back().first + ".";
        ConfigLine line{first.line, {prefix + first.text}};
        while (i < tokens.size() && tokens[i].line == first.line &&
               tokens[i].text != "{" && tokens[i].text != "}")
            line.tokens.push_back(tokens[i++].text);
        if (i < tokens.size() && tokens[i].text == "{") {
            ++i;
            if (line.tokens.size() > 2)
                error(first.line, "expected a block name and optional identifier");
            std::string key = line.tokens.front();
            if (line.tokens.size() == 2) key += "." + line.tokens.back();
            scopes.emplace_back(std::move(key), lines.size());
        } else {
            lines.push_back(std::move(line));
        }
    }
    if (!scopes.empty())
        error(tokens.back().line, "unclosed block " + scopes.back().first);
    return lines;
}

std::vector<ConfigToken> readConfigTokens(const std::filesystem::path& path) {
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("cannot open BabelSim dictionary: " + path.string());
    }

    std::vector<ConfigToken> tokens;
    std::string text;
    std::size_t number = 0;
    while (std::getline(input, text)) {
        ++number;
        const std::size_t comment = text.find('#');
        if (comment != std::string::npos)
            text.resize(comment);
        std::string word;
        const auto append = [&] {
            if (!word.empty()) {
                tokens.push_back({number, std::move(word)});
                word.clear();
            }
        };
        for (char character : text) {
            if (std::isspace(static_cast<unsigned char>(character))) {
                append();
            } else if (character == '{' || character == '}' || character == '(' ||
                       character == ')') {
                append();
                tokens.push_back({number, std::string(1, character)});
            } else {
                word += character;
            }
        }
        append();
    }
    return tokens;
}

} // babelsim 命名空间
