

all: DeveloperGuide.pdf

TEXFILES = MainDeveloperGuide.tex share_and_utility.tex \
           DeveloperGuide.tex    TitleDeveloperGuide.tex \
	   OASISInterface.tex    BuildSystem.tex \
	   ModelParameters.tex   SingleColumnTests.tex
BIBFILES = Biblio_Developer.bib

DeveloperGuide.pdf: DeveloperGuide.tex $(TEXFILES) $(BIBFILES) $(FIGURES)
	latex DeveloperGuide
	bibtex DeveloperGuide
	latex DeveloperGuide
	latex DeveloperGuide
	dvipdf DeveloperGuide

clean:
	  rm -f *.aux *.dvi *.pdf *.log *.toc *.lof *.lot *.bbl *.blg
