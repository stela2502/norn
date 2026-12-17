.PHONY: test test-functional test-functional-local test-functional-container test-all
FUNCTIONAL_CASES ?= bulk ont dream
NORN_PROFILE ?= local,apptainer
CONTAINER_PROFILE ?= local,apptainer
export NORN_PROFILE LUMRIK_IMAGE LUMRIK_BIN_DIR DREAM_OMMVERSE_INDEX DREAM_IMGT DREAM_FIXTURE

test:
	nf-test test

test-functional:
	@set -e; for fixture in $(FUNCTIONAL_CASES); do \
	    case $$fixture in bulk) script=run_bulk_fixture.sh;; ont) script=run_ont_reference_fixture.sh;; dream) script=run_dream_fixture.sh;; *) echo "Unknown fixture: $$fixture" >&2; exit 1;; esac; \
	    bash tests/$$script; \
	done

test-functional-local:
	$(MAKE) test-functional NORN_PROFILE=local

test-functional-container:
	$(MAKE) test-functional NORN_PROFILE=$(CONTAINER_PROFILE)

test-all: test test-functional-container
