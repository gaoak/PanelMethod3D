#pragma once

#include <fstream>
#include <string>

namespace apame {

// Mirrors the original func_message(): messages go to stdout and to the
// per-run log file, each prefixed with one space.
class Logger {
public:
    explicit Logger(const std::string& path);

    bool isOpen() const { return logFile.is_open(); }

    void message(const std::string& text);
    // Used for the final "Job complete" record, which the original wrote only
    // to the log file without the leading space.
    void logLine(const std::string& text);

private:
    std::ofstream logFile;
};

}  // namespace apame
