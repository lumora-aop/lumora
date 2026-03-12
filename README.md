# Lumora
Lumora is a symmetric cipher!

# Compile
You can compile different instances of Lumora into a single static library with
`make lib`.

# Test
Testing encryption and decryption with `make test`. A bash script will be
executed.

# Benchmarking
Benchmark instances of Lumora. Run `setup_bench.sh` with root privilege to
access cpu cycle counter. Essentially this script does the following:
- Set CPU governor to performance for better results.
```
sudo cpupower frequency-set --governor performance
```

- Disable CPU turbo for stable results.
```
echo "1" | sudo tee /sys/devices/system/cpu/intel_pstate/no_turbo
```

Simply `make bench` and run `./build/bin/benchX`. The compilation step might
take some time.

# Requirements
Requires GCC with a version that supports the bit operation builtins.
