#!/bin/bash

set -euo pipefail

# change to the dir of the script
cd $(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" &>/dev/null && pwd)

python -m unittest test.test_suite_all

uv version --bump patch
version="v$(uv version | cut -d" " -f2)"
git commit -am "release ${version}"
git push
gh release create "${version}" \
	--generate-notes \
	--fail-on-no-commits
git fetch --tags origin
