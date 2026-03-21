# Helium Atom Report

This folder contains the LaTeX report for the helium-atom simulation project.

## Structure

- `main.tex`: report entry point.
- `abstract.tex`: abstract text.
- `sections/`: main report sections (introduction, theory, method, results, discussion, conclusion).
- `figures/`: figures used by the report.
- `references.bib`: bibliography.

## Build

From this folder:

```bash
latexmk -pdf main.tex
```

Clean auxiliary files:

```bash
latexmk -c
```
