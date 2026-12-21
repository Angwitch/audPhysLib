#!/bin/sh
# Builds web/audphys_daw.wasm with clang's wasm32 target and the WASI sysroot (Ubuntu packages
# wasi-libc, libc++-18-dev-wasm32, libc++abi-18-dev-wasm32, libclang-rt-18-dev-wasm32).
set -e
cd "$(dirname "$0")"
ROOT=../..
OUT=build-wasm
mkdir -p $OUT
FLAGS="--target=wasm32-wasi -O3 -std=c++20 -isystem engine/wasm -nostdinc++ -isystem /usr/lib/llvm-18/include/wasm32-wasi/c++/v1 -isystem /usr/include/wasm32-wasi -I$ROOT/include -Iengine -DNDEBUG"
OBJS=""
for f in $(ls $ROOT/src/*.cpp | grep -v export.cpp) engine/instruments.cpp engine/studio.cpp engine/tables.cpp engine/wasm_api.cpp; do
	o=$OUT/$(basename $f .cpp).o
	clang++ $FLAGS -c $f -o $o &
	OBJS="$OBJS $o"
done
wait
wasm-ld --no-entry --export=_initialize --export=malloc --export=free --export-dynamic -z stack-size=4194304 \
	/usr/lib/wasm32-wasi/crt1-reactor.o $OBJS -L/usr/lib/wasm32-wasi -lc++ -lc++abi -lc \
	/usr/lib/llvm-18/lib/clang/18/lib/wasi/libclang_rt.builtins-wasm32.a -o web/audphys_daw.wasm
ls -l web/audphys_daw.wasm
