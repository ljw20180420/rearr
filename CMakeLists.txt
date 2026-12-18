cmake_minimum_required(VERSION 4.2.3)

project(${SKBUILD_PROJECT_NAME} LANGUAGES CXX)

add_executable(rearrangement core/Rearrangement/rearrangement.cpp)
target_compile_options(rearrangement PRIVATE -O3 -std=c++23 -static)
install(TARGETS rearrangement RUNTIME DESTINATION ${SKBUILD_SCRIPTS_DIR})
install(PROGRAMS core/Rearrangement/correct_micro_homology.awk DESTINATION ${SKBUILD_SCRIPTS_DIR})
install(PROGRAMS core/removeDuplicates.sh DESTINATION ${SKBUILD_SCRIPTS_DIR})
install(PROGRAMS core/demultiplex/demultiplex.sh DESTINATION ${SKBUILD_SCRIPTS_DIR})
install(PROGRAMS core/demultiplex/getAlignPos.awk DESTINATION ${SKBUILD_SCRIPTS_DIR})
install(PROGRAMS core/workFlow.mak DESTINATION ${SKBUILD_SCRIPTS_DIR})
install(PROGRAMS core/runWorkFlow.sh DESTINATION ${SKBUILD_SCRIPTS_DIR})
