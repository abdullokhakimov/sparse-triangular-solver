cmake_minimum_required(VERSION 3.20)

project(EnvironmentCheck LANGUAGES CXX)

add_executable(check check.cpp)

set_target_properties(check PROPERTIES
    CXX_STANDARD 17
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
)