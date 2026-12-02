cmake_minimum_required(VERSION 3.20)

project(EnvironmentCheck LANGUAGES CXX)

add_executable(prototype prototype.cpp)

set_target_properties(prototype PROPERTIES
    CXX_STANDARD 17
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
)