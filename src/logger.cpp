#include "logger.hpp"

#include <iostream>

namespace panel {

Logger::Logger(const std::string& path)
    : logFile(path, std::ios::out | std::ios::trunc) {}

void Logger::message(const std::string& text) {
    std::cout << ' ' << text << '\n';
    std::cout.flush();
    logFile << ' ' << text << '\n';
    logFile.flush();
}

void Logger::logLine(const std::string& text) {
    logFile << text << '\n';
    logFile.flush();
}

}  // namespace panel
