# Lumora implementation for x86-64
This is the C implementation of Lumora.

Lumora is a family of arithmetization-oriented wide block ciphers designed for
efficient use inside ZK circuits and for applications to post-quantum
signatures. You may find all the details in the paper [here]().

There exist three instances of Lumora:
- Lumora(256, 16) for $n=16$ also refered to as `lumora16` in the code.
- Lumora(512, 32) for $n=32$ also refered to as `lumora32` in the code.
- Lumora(1024, 64) for $n=64$ also refered to as `lumora64` in the code.

## Compilation
Compiling Lumora requires (tested version)
- GCC (>= 14.2.0).
You can compile different instances of Lumora into three static libraries with
`make lib`.

### Testing
To compile and test the Lumora cipher: `make test`. All three instances of
Lumora will be tested.

### Benchmarking
Benchmarks are done in C++ using the [nanobench](https://nanobench.ankerl.com/)
microbenchmarking library.

Accessing CPU related metrics such as the cycle counter requires some setup.
Run `setup_bench.sh` with root privilege to do so.

To compile and benchmark instances of Lumora: `make bench`. It may take some
time for the first compilation. It will produce four binaries
`./build/bin/benchX`, one for each instance of Lumora and one for the finite
field operations.


## Platform specifics
We are currently using [Intel's intrinsics](https://www.intel.com/content/www/us/en/docs/intrinsics-guide/index.html) in our implementation. Specifically the SSE2 and
PCLMULQDQ instruction sets.

We also make use of GCC's [Bit Operation Builtins](https://gcc.gnu.org/onlinedocs/gcc/Bit-Operation-Builtins.html).
