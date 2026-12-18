# Build the two GNtools documentation sites.
#
#   make user       -> _build/user      (user guide)
#   make developer  -> _build/developer (developer guide)
#   make html       -> both
#   make clean      -> remove _build

SPHINXBUILD ?= sphinx-build
SPHINXOPTS  ?=

.PHONY: all html user developer clean update-api

all: html

html: user developer

user:
	$(SPHINXBUILD) -b html $(SPHINXOPTS) user _build/user

developer:
	$(SPHINXBUILD) -b html $(SPHINXOPTS) developer _build/developer

update-api:
	python3 update_api_index.py

clean:
	rm -rf _build
