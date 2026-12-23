#!/bin/bash

cd -- "$(dirname -- "${BASH_SOURCE[0]}")" || exit 1

makeTarget="example.alg" \
	fastqFiles="example.fq" \
	markerIndices="example.fa" \
	minScores=20 \
	refFile="example.ref" \
	runWorkFlow.sh --always-make

if diff example.alg example.alg.bak; then
	echo "success" >&2
else
	echo "fail" >&2
fi
