#!/bin/bash

cd -- "$(dirname -- "${BASH_SOURCE[0]}")" || exit 1

rm -rf SIQ/bin
# -g Generate all debugging info
javac \
	-classpath 'SIQ/libraries/*' \
	-sourcepath SIQ/src \
	-d SIQ/bin \
	SIQ/src/my/my_SIQ.java
