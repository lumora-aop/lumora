#!/bin/bash

RED='\033[0;31m'
GREEN='\033[0;32m'
NC='\033[0m' # No Color

# LUMORA 16.
L16_FAILS=0
for i in $(seq 1 1000); do
    ./build/bin/lumora16
    T16=$?
    if [ "${T16}" -ne 0 ]; then
        L16_FAILS+=1;
    fi
done

if [ "${L16_FAILS}" -eq 0 ]; then
    echo -e "Lumora16: ${GREEN}OK${NC}"
else
    echo -e "Lumora16: ${RED}KO${NC}"
fi

# LUMORA 32.
L32_FAILS=0
for i in $(seq 1 1000); do
    ./build/bin/lumora32
    T32=$?
    if [ "${T32}" -ne 0 ]; then
        L32_FAILS+=1;
    fi
done

if [ "${L32_FAILS}" -eq 0 ]; then
    echo -e "Lumora32: ${GREEN}OK${NC}"
else
    echo -e "Lumora32: ${RED}KO${NC}"
fi

# LUMORA 64.
L64_FAILS=0
for i in $(seq 1 1000); do
    ./build/bin/lumora64
    T64=$?
    if [ "${T64}" -ne 0 ]; then
        L64_FAILS+=1;
    fi
done

if [ "${L64_FAILS}" -eq 0 ]; then
    echo -e "Lumora64: ${GREEN}OK${NC}"
else
    echo -e "Lumora64: ${RED}KO${NC}"
fi
