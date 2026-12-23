#!/usr/bin/env bash
# build-probe.sh <ij.jar> : needs javac on PATH (any JDK that can target Java 8)
cd "$(dirname "$0")/.." && rm -rf build && mkdir -p build/c && javac -nowarn -source 8 -target 8 -d build/c -cp "$1" probe/Phase0_Probe.java && cp probe/plugins.config build/c && jar cf build/Phase0_Probe.jar -C build/c .
