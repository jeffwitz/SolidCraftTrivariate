# The distributed figures permit a PDF-only rebuild without Python or VTK.
PYTHON ?= python3
BUILD ?= ../build/article/tex
export OPENBLAS_NUM_THREADS = 1
export SOURCE_DATE_EPOCH = 1797724800
export FORCE_SOURCE_DATE = 1

.PHONY: all paper figures diagrams surfaces travel sweeps check dois previews
all: paper
paper:
	mkdir -p $(BUILD)
	latexmk -lualatex -outdir=$(BUILD) -halt-on-error -interaction=nonstopmode article.tex
	cp $(BUILD)/article.pdf article.pdf
figures: diagrams surfaces travel sweeps
	$(PYTHON) script/previews.py
previews:
	$(PYTHON) script/previews.py
diagrams:
	$(PYTHON) script/construction.py
	$(PYTHON) script/refinement.py
travel:
	$(PYTHON) script/travel_views.py
sweeps:
	$(PYTHON) script/sweeps.py
surfaces:
	$(PYTHON) script/volumes.py
check:
	$(PYTHON) script/verify_dois.py --offline
	$(PYTHON) script/check_archive.py
dois:
	$(PYTHON) script/verify_dois.py
