#pragma once
// OMFEM became AlfFEM: a setting under its former name would be ignored without a word, so it stops the run.
#include <cstdio>
#include <optional>
#include <stdexcept>
#include <string>

#ifndef _WIN32
extern "C" { extern char** environ; }   // as unistd.h declares it
#endif

namespace mvb::mesh {

// The message for the first OMFEM_* variable in the environment, nothing when there is none.
inline std::optional<std::string> former_setting_error() {
#ifndef _WIN32
    for (char** e = environ; e && *e; ++e) {
        const std::string entry(*e);
        if (entry.rfind("OMFEM_", 0) != 0) continue;
        const std::string name = entry.substr(0, entry.find('='));
        return "the setting " + name + " is now called ALFFEM_" + name.substr(6) + " (OMFEM was renamed to AlfFEM); unset the old one";
    }
#endif
    return std::nullopt;
}

inline void refuse_former_settings() {
    if (const auto e = former_setting_error()) throw std::runtime_error(*e);
}

// For a program's main(): prints the message and is true when it must stop.
inline bool former_settings_stop() {
    const auto e = former_setting_error();
    if (e) std::fprintf(stderr, "error: %s\n", e->c_str());
    return e.has_value();
}

}  // namespace mvb::mesh
