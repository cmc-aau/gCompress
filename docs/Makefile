# The documentation site, https://cmc-aau.github.io/gCompress
#   pip install -r requirements.txt
#   make html            build it in build/html
#   make commands        write src/using/commands.md again from `gcompress --help`
#   ./publish.sh         build it and put it on the branch gh_pages

SPHINXOPTS    ?= -W --keep-going
SPHINXBUILD   ?= sphinx-build
SOURCEDIR     = src
BUILDDIR      = build
GCOMPRESS     ?= ../gcompress/target/release/gcompress

.PHONY: html commands clean

html:
	@$(SPHINXBUILD) -b html "$(SOURCEDIR)" "$(BUILDDIR)/html" $(SPHINXOPTS)

commands:
	python3 make_commands.py "$(GCOMPRESS)" > "$(SOURCEDIR)/using/commands.md"

clean:
	rm -rf build
