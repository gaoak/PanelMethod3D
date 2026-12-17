#include "logger.hpp"

#include <iostream>

namespace apame {

Logger::Logger(const std::string& path)
    : log_(path, std::ios::out | std::ios::trunc) {}

void Logger::message(const std::string& text) {
    std::cout << ' ' << text << '\n';
    std::cout.flush();
    log_ << ' ' << text << '\n';
    log_.flush();
}

void Logger::logLine(const std::string& text) {
    log_ << text << '\n';
    log_.flush();
}

}  // namespace apame
