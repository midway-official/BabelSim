#include "catalog.h"

#include <iomanip>
#include <iostream>
#include <sstream>

namespace babelsim::io {
namespace {
std::string escaped(const std::string& text) {
    std::ostringstream result;
    for (unsigned char character : text) {
        switch (character) {
        case '"':
            result << "\\\"";
            break;
        case '\\':
            result << "\\\\";
            break;
        case '\n':
            result << "\\n";
            break;
        case '\r':
            result << "\\r";
            break;
        case '\t':
            result << "\\t";
            break;
        default:
            if (character < 0x20)
                result << "\\u" << std::hex << std::setw(4) << std::setfill('0')
                       << static_cast<unsigned int>(character) << std::dec;
            else
                result << character;
        }
    }
    return result.str();
}
std::string quote(const std::string& text) {
    return "\"" + escaped(text) + "\"";
}
} // namespace

void listModule(const std::string& name, bool solver) {
    std::cout << name << (solver ? " (solver)" : " (model)") << '\n';
}

void describeModule(const std::string& name, bool solver, const char* summary, bool json) {
    const std::string kind = solver ? "solver" : "model";
    const std::string text = summary ? summary : "";
    if (json) {
        std::cout << "{\"title\": " << quote(name) << ", \"kind\": " << quote(kind)
                  << ", \"description\": " << quote(text) << "}\n";
    } else {
        std::cout << "# " << name << " (" << kind << ")\n";
        if (!text.empty()) std::cout << "\n" << text << '\n';
        std::cout << "\nUse -case <directory> -show-config to inspect the initialized case.\n";
    }
}
} // namespace babelsim::io
