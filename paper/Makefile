PDF := orbit-batch.pdf
TEX := main.tex
FIGS := fig_pipeline.pdf fig_preprocessing.pdf

.PHONY: all figures clean

all: $(PDF)

$(PDF): $(TEX) $(FIGS)
	@if command -v pdflatex >/dev/null 2>&1; then \
		pdflatex -interaction=nonstopmode -halt-on-error $(TEX); \
		pdflatex -interaction=nonstopmode -halt-on-error $(TEX); \
	elif command -v tectonic >/dev/null 2>&1; then \
		tectonic -X compile $(TEX); \
	else \
		echo "Error: neither pdflatex nor tectonic found in PATH." >&2; \
		exit 1; \
	fi
	cp main.pdf $(PDF)

figures:
	python3 make_pipeline.py
	python3 make_preprocessing_fig.py

clean:
	rm -f main.aux main.log main.out main.toc main.xdv main.pdf fig_pipeline.png fig_preprocessing.png
