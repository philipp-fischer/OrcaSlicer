# Build with debug info (seems to rebuild every time)
./build_linux.sh -e -s

# Fast incremental build:
cmake --build build-dbginfo --config RelWithDebInfo --target OrcaSlicer --parallel 16
