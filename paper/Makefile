PYTHON ?= python3

.PHONY: all figures pdf clean

all: figures pdf

figures:
	$(PYTHON) make_figures.py

pdf: main.pdf

main.pdf: main.tex refs.bib figures/fig1_mechanism.pdf figures/fig2_crossover_dilation.pdf figures/fig3_corpus_and_blind.pdf figures/fig4_robustness.pdf figures/fig5_experiments.pdf
	pdflatex -interaction=nonstopmode main.tex
	bibtex main
	pdflatex -interaction=nonstopmode main.tex
	pdflatex -interaction=nonstopmode main.tex
	pdflatex -interaction=nonstopmode main.tex

clean:
	rm -f main.aux main.bbl main.blg main.log main.out main.fls main.fdb_latexmk main.synctex.gz mainNotes.bib
