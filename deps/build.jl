# Builds the shared library from the submodule with its CMake preset.
source = joinpath(dirname(@__DIR__), "SOFOpt")
isfile(joinpath(source, "CMakeLists.txt")) ||
    error("The SOFOpt submodule is missing. Run: git submodule update --init --recursive")
preset = Sys.iswindows() ? "SOFOpt-MSVC" : "SOFOpt-Linux"
run(Cmd(`cmake --preset $preset -DBUILD_TESTING=OFF`; dir=source))
run(Cmd(`cmake --build out/build/$preset --target SOFOpt_Lib --parallel`; dir=source))
