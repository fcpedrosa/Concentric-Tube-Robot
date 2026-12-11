# A minimal downstream project: consumes an INSTALLED ctr_kinematics package
# exactly as users do. Driven by the ctr_package_* tests in ../CMakeLists.txt.
cmake_minimum_required(VERSION 3.26)
project(ctr_package_consumer LANGUAGES CXX)

find_package(ctr_kinematics 4 CONFIG REQUIRED)

add_executable(consumer consumer.cpp)
target_link_libraries(consumer PRIVATE ctr::kinematics)
