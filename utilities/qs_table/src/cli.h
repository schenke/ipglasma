// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
// This file is part of IP-Glasma; the license text is in LICENSE.

// Command-line helpers shared by the tools: parameter options and safe output.
#pragma once
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "qs/parameters.h"

#if !defined(_WIN32)
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace qs::cli {

// Usage errors (exit code 2) are distinguished from runtime errors (exit 1).
struct UsageError : std::invalid_argument {
    using std::invalid_argument::invalid_argument;
};

// Provenance of a run that changed nothing: the built-in defaults.
inline const std::string kDefaultProvenance = "preset ipglasma (default)";

inline constexpr const char* kParameterHelp =
    "  --preset NAME       start from a preset: ipglasma (default), "
    "rezaeian2013\n"
    "  --config FILE       read 'key value' lines (see --print-params for all "
    "keys)\n"
    "  --set KEY=VALUE     set one parameter (repeatable; applied in order)\n";

// Consumes the parameter options at argv[i] (advancing i) and returns true,
// or returns false if argv[i] is not a parameter option. Options are applied
// in the order given; --preset resets all earlier settings.
inline bool parse_parameter_option(
    int argc, char** argv, int& i, Parameters& p,
    std::string* provenance = nullptr) {
    const std::string opt = argv[i];
    if (opt != "--preset" && opt != "--config" && opt != "--set") return false;
    if (i + 1 >= argc) throw UsageError(opt + " needs an argument");
    const std::string arg = argv[++i];
    try {
        if (opt == "--preset") {
            p = preset(arg);
            if (provenance) *provenance = "preset " + arg;
        } else if (opt == "--config") {
            ConfigInfo info;
            read_config_file(p, arg, &info);
            if (provenance) {
                const std::string recorded =
                    info.recorded_provenance.empty()
                        ? ""
                        : "; the file records: " + info.recorded_provenance;
                if (info.keys_set >= number_of_parameters()
                    && *provenance == kDefaultProvenance) {
                    *provenance = "configuration loaded from " + arg
                                  + " (all keys set" + recorded + ")";
                } else {
                    *provenance += ", then --config " + arg + " ("
                                   + std::to_string(info.keys_set) + " of "
                                   + std::to_string(number_of_parameters())
                                   + " keys" + recorded + ")";
                }
            }
        } else {
            const auto eq = arg.find('=');
            if (eq == std::string::npos || eq == 0)
                throw std::invalid_argument(
                    "--set needs KEY=VALUE, got '" + arg + "'");
            set_parameter(p, arg.substr(0, eq), arg.substr(eq + 1));
            if (provenance) *provenance += ", then --set " + arg;
        }
    } catch (const std::invalid_argument& e) {
        throw UsageError(e.what());
    }
    return true;
}

// True if a directory entry exists at `path`, including a dangling symlink
// or an unreadable file (POSIX lstat). Throws if existence cannot be decided.
inline bool path_exists(const std::string& path) {
#if !defined(_WIN32)
    struct stat st;
    if (lstat(path.c_str(), &st) == 0) return true;
    if (errno == ENOENT) return false;
    throw std::runtime_error(
        "cannot check '" + path + "': " + std::strerror(errno));
#else
    if (FILE* f = std::fopen(path.c_str(), "r")) {
        std::fclose(f);
        return true;
    }
    return false;
#endif
}

inline bool is_directory(const std::string& path) {
#if !defined(_WIN32)
    struct stat st;
    return stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
#else
    (void)path;
    return false;
#endif
}

#if !defined(_WIN32)
namespace detail {
// A uniquely named, empty file next to `path` (mkstemp), with normal
// permissions (0666 & ~umask). Returns its name and leaves it open in *fd.
inline std::string make_temp_next_to(
    const std::string& path, const char* tag, int* fd) {
    std::string pattern = path + tag + "XXXXXX";
    std::vector<char> name(pattern.begin(), pattern.end());
    name.push_back('\0');
    *fd = mkstemp(name.data());
    if (*fd < 0)
        throw std::runtime_error(
            "cannot create a temporary file next to '" + path
            + "': " + std::strerror(errno));
    const mode_t mask = umask(0);
    umask(mask);
    fchmod(*fd, 0666 & ~mask);
    return std::string(name.data());
}

// Writes content to a new temporary file next to path; returns its name.
// On failure the temporary file is removed and nothing else is touched.
inline std::string stage(const std::string& path, const std::string& content) {
    int fd = -1;
    const std::string tmp = make_temp_next_to(path, ".", &fd);
    bool ok = true;
    std::size_t done = 0;
    while (ok && done < content.size()) {
        const ssize_t n =
            write(fd, content.data() + done, content.size() - done);
        if (n < 0 && errno == EINTR) continue;
        ok = n > 0;
        if (ok) done += static_cast<std::size_t>(n);
    }
    std::string why = ok ? "" : std::strerror(errno);
    if (ok && fsync(fd) != 0) {
        ok = false;
        why = std::strerror(errno);
    }
    if (close(fd) != 0 && ok) {
        ok = false;
        why = std::strerror(errno);
    }
    if (!ok) {
        unlink(tmp.c_str());
        throw std::runtime_error("write to '" + tmp + "' failed: " + why);
    }
    return tmp;
}
}  // namespace detail
#endif

// Writes several files as one unit, in the given order.
//  1. Every file is first written completely to its own temporary file next
//     to its destination. A failure here (disk full, quota, file-size limit)
//     removes the temporary files and leaves all existing files untouched.
//  2. The files are then moved into place one by one. Without `force`, link()
//     refuses atomically if a destination exists (also if it appeared after
//     the check). With `force`, an existing destination is first renamed to a
//     backup, so a symlink is replaced itself, not its target.
//  3. If any step of 2 fails, the files already moved are rolled back: the
//     backups are restored and newly created files removed, so the previous
//     set of files is kept. On success the backups are deleted.
// This is not a transaction against a crash or power loss during step 2.
// On Windows (untested) each file is written through a temporary file and a
// rename, without the rollback.
inline void write_files(
    const std::vector<std::pair<std::string, std::string>>& files, bool force) {
    for (const auto& f : files) {
        if (is_directory(f.first))
            throw std::runtime_error("'" + f.first + "' is a directory");
        if (!force && path_exists(f.first))
            throw std::runtime_error(
                "'" + f.first
                + "' exists; refusing to overwrite it (use --force)");
    }
#if !defined(_WIN32)
    std::vector<std::string> staged;
    try {
        for (const auto& f : files)
            staged.push_back(detail::stage(f.first, f.second));
    } catch (...) {
        for (const auto& t : staged) unlink(t.c_str());
        throw;
    }
    struct Done {
        std::string path, backup;  // backup empty: the file did not exist
    };
    std::vector<Done> done;
    auto roll_back = [&]() {
        for (auto it = done.rbegin(); it != done.rend(); ++it) {
            if (it->backup.empty())
                unlink(it->path.c_str());
            else
                rename(it->backup.c_str(), it->path.c_str());
        }
        for (const auto& t : staged) unlink(t.c_str());
    };
    for (std::size_t k = 0; k < files.size(); ++k) {
        const std::string& path = files[k].first;
        const std::string& tmp = staged[k];
        std::string error;
        if (!force) {
            if (link(tmp.c_str(), path.c_str()) == 0) {
                unlink(tmp.c_str());
                done.push_back({path, ""});
                continue;
            }
            error =
                errno == EEXIST
                    ? "'" + path
                          + "' exists; refusing to overwrite it (use --force)"
                    : "cannot create '" + path + "': " + std::strerror(errno)
                          + " (a file system without hard links needs --force)";
        } else {
            std::string backup;
            if (path_exists(path)) {
                int fd = -1;
                backup = detail::make_temp_next_to(path, ".backup-", &fd);
                close(fd);
                if (rename(path.c_str(), backup.c_str()) != 0) {
                    const std::string why = std::strerror(errno);
                    unlink(backup.c_str());
                    roll_back();
                    throw std::runtime_error(
                        "cannot move '" + path + "' aside: " + why);
                }
            }
            if (rename(tmp.c_str(), path.c_str()) == 0) {
                done.push_back({path, backup});
                continue;
            }
            error = "cannot rename '" + tmp + "' to '" + path
                    + "': " + std::strerror(errno);
            if (!backup.empty()) rename(backup.c_str(), path.c_str());
        }
        roll_back();
        throw std::runtime_error(error + " (previous files kept)");
    }
    for (const auto& d : done)
        if (!d.backup.empty()) unlink(d.backup.c_str());
#else
    for (const auto& f : files) {
        const std::string tmp = f.first + ".partial";
        FILE* fp = std::fopen(tmp.c_str(), "wb");
        if (!fp)
            throw std::runtime_error("cannot open '" + tmp + "' for writing");
        const bool ok = std::fwrite(f.second.data(), 1, f.second.size(), fp)
                            == f.second.size()
                        && std::fflush(fp) == 0;
        if (std::fclose(fp) != 0 || !ok
            || std::rename(tmp.c_str(), f.first.c_str()) != 0) {
            std::remove(tmp.c_str());
            throw std::runtime_error("write to '" + f.first + "' failed");
        }
    }
#endif
}

inline void write_file_atomically(
    const std::string& path, const std::string& content, bool force) {
    write_files({{path, content}}, force);
}

inline void write_stdout(const std::string& content) {
    if (std::fwrite(content.data(), 1, content.size(), stdout) != content.size()
        || std::fflush(stdout) != 0)
        throw std::runtime_error("write to standard output failed");
}

}  // namespace qs::cli
