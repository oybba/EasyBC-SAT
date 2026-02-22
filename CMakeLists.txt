cmake_minimum_required(VERSION 3.16)
project(EasyBC)

set(CMAKE_CXX_STANDARD 20)

set(CMAKE_PREFIX_PATH "/usr/bin/flex")

# 设置 Gurobi 的路径
#set(GUROBI_PATH "/home/oybb/Desktop/gurobi/gurobi1103/linux64")
# 上海科技大学
set(GUROBI_PATH "/home/ouyang/gurobi1103/linux64")

INCLUDE_DIRECTORIES(${CMAKE_CURRENT_BINARY_DIR})
INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR})
INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/include)
INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/include/preprocessing)
INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/include/branchNum)
INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/include/differentialCrypt)
INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/include/diffSingleKey)
INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/include/sbox)
INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/include/util)
INCLUDE_DIRECTORIES(${PROJECT_SOURCE_DIR}/data)
INCLUDE_DIRECTORIES(${PROJECT_SOURCE_DIR}/z3/include)

INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/include/truncatedDifferential)
INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/include/truncatedDifferentialBPT)
INCLUDE_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/include/branchingPropertyTable)

INCLUDE_DIRECTORIES(/home/ouyang/cadical/src/)
INCLUDE_DIRECTORIES(/home/ouyang/pblib/pblib/)

INCLUDE_DIRECTORIES(/usr/include/)
LINK_DIRECTORIES(/usr/lib)
INCLUDE_DIRECTORIES(/usr/local/include/)
LINK_DIRECTORIES(/usr/local/lib)

#INCLUDE_DIRECTORIES(YourGurobiPath)
#LINK_DIRECTORIES(YourGurobiPath)

# 包含 Gurobi 的头文件
include_directories(${GUROBI_PATH}/include)
# 链接 Gurobi 的库文件
link_directories(${GUROBI_PATH}/lib)

set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -fopenmp")
set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g2 -gdwarf-2")

set(GUROBI_DIR "/home/ouyang/gurobi1103/linux64")
set(GUROBI_LIB "${GUROBI_DIR}/lib")  # 假设库文件在 'lib' 子目录下
set(GUROBI_INCLUDE "${GUROBI_DIR}/include")

FIND_PACKAGE(FLEX REQUIRED)
FIND_PACKAGE(BISON REQUIRED)
message( ${CMAKE_CURRENT_SOURCE_DIR} )
BISON_TARGET(parser lib/language/parser.y ${CMAKE_CURRENT_BINARY_DIR}/parser.cpp
        DEFINES_FILE ${CMAKE_CURRENT_BINARY_DIR}/parser.h
        )
FLEX_TARGET(lexer lib/language/lexer.l ${CMAKE_CURRENT_BINARY_DIR}/lexer.cpp)

ADD_FLEX_BISON_DEPENDENCY(lexer parser)

ADD_EXECUTABLE(EasyBC
        ${FLEX_lexer_OUTPUTS}
        ${BISON_parser_OUTPUTS}
        main.cpp
        include/preprocessing/Value.h
        include/preprocessing/Interpreter.h
        include/preprocessing/ValueCommon.h
        include/preprocessing/ThreeAddressNode.h
        include/preprocessing/ProcedureH.h
        include/preprocessing/Transformer.h
        include/branchNum/BranchNum.h
        include/differential/DiffSBMILP.h
        include/differential/DiffSWMILP.h
        include/differential/DiffMILPcons.h
        include/interpreter/semanticInter.h
        include/sbox/SboxModel.h
        include/sbox/SboxExtC.h
        include/sbox/Check.h
        include/sbox/Reduction.h
        include/sbox/superball.h
        include/sbox/superballMGR.h
        include/sbox/SyntaxGuided.h
        include/util/utilities.h
        lib/preprocessing/ASTNode.cpp
        lib/preprocessing/ValueCommon.cpp
        lib/preprocessing/ProcedureH.cpp
        lib/preprocessing/Transformer.cpp
        lib/branchNum/BranchNum.cpp
        lib/interpreter/semanticInter.cpp
        lib/sbox/SboxModel.cpp
        lib/sbox/Check.cpp
        lib/sbox/Reduction.cpp
        lib/sbox/superball.cpp
        lib/sbox/superballMGR.cpp
        lib/util/utilities.cpp
        lib/differential/DiffSBMILP.cpp
        lib/differential/DiffSWMILP.cpp
        lib/differential/DiffMILPcons.cpp
        include/truncatedDifferential/TruncatedDiffMILPcons.h
        include/truncatedDifferential/TruncatedDiffSBMILP.h
        include/truncatedDifferential/TruncatedDiffSWMILP.h
        lib/truncatedDifferential/TruncatedDiffMILPcons.cpp
        lib/truncatedDifferential/TruncatedDiffSBMILP.cpp
        lib/truncatedDifferential/TruncatedDiffSWMILP.cpp
        include/truncatedDifferentialBPT/TruncDiffBPTMILPcons.h
        include/truncatedDifferentialBPT/TruncDiffBPTSBMILP.h
        include/truncatedDifferentialBPT/TruncDiffBPTSWMILP.h
        lib/truncatedDifferentialBPT/TruncDiffBPTMILPcons.cpp
        lib/truncatedDifferentialBPT/TruncDiffBPTSBMILP.cpp
        lib/truncatedDifferentialBPT/TruncDiffBPTSWMILP.cpp
        include/branchingPropertyTable/BranchingPropertyTableCalculator.h
        lib/branchingPropertyTable/BranchingPropertyTableCalculator.cpp
        lib/branchingPropertyTable/BPTReduction.cpp
        include/branchingPropertyTable/BPTReduction.h
        lib/branchingPropertyTable/BPTCheck.cpp
        include/branchingPropertyTable/BPTCheck.h
        include/differential/DiffSATcons.h
        lib/differential/DiffSATcons.cpp
        lib/differential/DiffSWSAT.cpp
        include/differential/DiffSWSAT.h
        include/differential/DiffSBSAT.h
        lib/differential/DiffSBSAT.cpp
)

#find_library(gurobi_static NAMES libgurobi_g++5.2.a
#        PATHS YourGurobiLib)
#
#find_library(gurobi_dynamic NAMES libgurobi100.so
#        PATHS YourGurobiLib)

# 查找静态库
find_library(gurobi_static NAMES gurobi_c++  # 注意这里不需要前缀 'lib' 和后缀 '.a'
        PATHS ${GUROBI_LIB})

# 查找动态库
find_library(gurobi_dynamic NAMES gurobi110  # 注意这里不需要前缀 'lib' 和后缀 '.so'
        PATHS ${GUROBI_LIB})

if(NOT gurobi_static)
    message(FATAL_ERROR "Failed to find Gurobi lib")
endif()
message(${gurobi_static})
message(${gurobi_dynamic})

TARGET_LINK_LIBRARIES(EasyBC ${FLEX_LIBRARIES} jsoncpp)
TARGET_LINK_LIBRARIES(EasyBC ${gurobi_static} ${gurobi_dynamic} ${PROJECT_SOURCE_DIR}/z3/bin/libz3.so)
TARGET_LINK_LIBRARIES(EasyBC /home/ouyang/cadical/build/libcadical.a )
TARGET_LINK_LIBRARIES(EasyBC /home/ouyang/pblib/build/libpb.a )