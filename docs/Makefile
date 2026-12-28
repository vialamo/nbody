# Makefile for generating docs

BOOK_SRC = source/notes.md
BOOK_PDF = build/notes.pdf
BOOK_EPUB = build/notes.epub
BOOK_TITLE = "Notes on Cosmological Simulations"

METHODS_SRC = source/methods.md
METHODS_PDF = build/methods.pdf
METHODS_EPUB = build/methods.epub
METHODS_TITLE = "Methods"

MFM_SRC = source/mfm.md
MFM_PDF = build/mfm.pdf
MFM_EPUB = build/mfm.epub
MFM_TITLE = "MFM"

.PHONY: all epub pdf book methods mfm clean

# Default target
all: epub pdf

# Explicit targets
epub: $(BOOK_EPUB) $(METHODS_EPUB) $(MFM_EPUB)
pdf: $(BOOK_PDF) $(METHODS_PDF) $(MFM_PDF)
book: $(BOOK_EPUB) $(BOOK_PDF)
methods: $(METHODS_EPUB) $(METHODS_PDF)
mfm: $(MFM_EPUB) $(MFM_PDF)

# Book targets
$(BOOK_EPUB): $(BOOK_SRC) $(CSS)
	@mkdir -p build
	pandoc $(BOOK_SRC) -o $@ --mathml --to=epub3 -V documentclass=book --metadata title=$(BOOK_TITLE)

$(BOOK_PDF): $(BOOK_SRC)
	@mkdir -p build
	pandoc $(BOOK_SRC) -V geometry:"margin=0.8in" -V documentclass=book -V papersize=a4 --toc --toc-depth=3 -o $@

# Methods targets
$(METHODS_EPUB): $(METHODS_SRC) $(CSS)
	@mkdir -p build
	pandoc $(METHODS_SRC) -o $@ --mathml --to=epub3 -V documentclass=article --metadata title=$(METHODS_TITLE)

$(METHODS_PDF): $(METHODS_SRC)
	@mkdir -p build
	pandoc $(METHODS_SRC) -V geometry:"margin=0.8in" -V documentclass=article -V papersize=a4 -o $@

# MFM targets
$(MFM_EPUB): $(MFM_SRC) $(CSS)
	@mkdir -p build
	pandoc $(MFM_SRC) -o $@ --mathml --to=epub3 -V documentclass=article --metadata title=$(MFM_TITLE)

$(MFM_PDF): $(MFM_SRC)
	@mkdir -p build
	pandoc $(MFM_SRC) -V geometry:"margin=0.8in" -V documentclass=article -V papersize=a4 -o $@

# Clean up generated files
clean:
	rm -rf build/
