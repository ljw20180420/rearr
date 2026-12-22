#!/bin/bash

set -euo pipefail

# change to the dir of the script
cd $(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" &>/dev/null && pwd)

wait_for_pypi_update() {
	local version=$1

	# Wait until PyPI JSON API reflects the new release
	for i in $(seq 1 12); do
		STATUS=$(curl -s -o /dev/null -w "%{http_code}" "https://pypi.org/pypi/rearr/${version}/json")
		[ "$STATUS" -eq 200 ] && break
		sleep 5
	done
}

correct_meta() {
	sed -i -E '
		/noarch: python/d
		/number: 0/a\  run_exports:\n    - {{ pin_subpackage("rearr", max_pin="x.x") }}\n  skip: true  # [not linux]
		/requirements:/a\  build:\n    - {{ stdlib("c") }}\n    - {{ compiler("c") }}\n    - {{ compiler("cxx") }}\n    - cmake\n    - ninja
		/run:/{
			n;c\    - make\n    - file\n    - sed\n    - gawk\n    - samtools\n    - bowtie2
		}
		/- pip check/a\    - rearrangement -h\n    - rearrangement --version
	' recipes/rearr/meta.yaml
}

test_bioconda() {
	bioconda-utils lint \
		--packages rearr \
		--loglevel debug
	bioconda-utils build \
		--packages rearr \
		--loglevel debug
}

repository_owner=$1
version=$2
mode=$3

wait_for_pypi_update ${version}

gh repo fork bioconda/bioconda-recipes --clone=false
gh repo sync "${repository_owner}/bioconda-recipes" --branch master --force
if [ -d bioconda-recipes ]; then
	cd bioconda-recipes
	git fetch --depth=1 origin master
else
	gh repo clone "${repository_owner}/bioconda-recipes" -- --depth=1
	cd bioconda-recipes
fi

git checkout -B "update_rearr" origin/master
if hash grayskull; then
	grayskull pypi --no-use-v1-format --output recipes -- rearr==${version}
else
	pipx run grayskull pypi --no-use-v1-format --output recipes -- rearr==${version}
fi
correct_meta
rm recipes/rearr/LICENSE.md recipes/rearr/run_test.sh || true

if [[ "${mode}" == "formal" ]]; then
	git add recipes/rearr
	git -c user.name='github-actions[bot]' \
		-c user.email='41898282+github-actions[bot]@users.noreply.github.com' \
		commit -m "Update rearr to ${version}"
	git -c credential.helper= \
		-c credential.helper='!gh auth git-credential' \
		push -u -f origin update_rearr
	gh pr create \
		--repo "bioconda/bioconda-recipes" \
		--head "ljw20180420:update_rearr" \
		--fill --template "PULL_REQUEST_TEMPLATE.md" || true
else
	test_bioconda
fi
