#!/usr/bin/env python3
"""
Convert a C/C++ codebase (.h, .cpp, etc.) into a mobile-friendly EPUB e-book,
with each source file as its own chapter.

Zero external dependencies required (uses Python stdlib).
If `pygments` is installed (`pip install pygments`), C++ syntax highlighting
is automatically enabled (unless --no-highlight is passed).
"""

import argparse
import datetime
import html
import os
import sys
import uuid
import zipfile
from pathlib import Path

try:
    from pygments import highlight
    from pygments.formatters import HtmlFormatter
    from pygments.lexers import CppLexer, get_lexer_for_filename
    from pygments.util import ClassNotFound

    HAS_PYGMENTS = True
except ImportError:
    HAS_PYGMENTS = False


DEFAULT_EXTENSIONS = {".h", ".hpp", ".hh", ".hxx", ".cpp", ".cc", ".cxx", ".c"}
DEFAULT_EXCLUDES = {
    "build",
    "cmake-build-debug",
    "cmake-build-release",
    ".git",
    ".vscode",
    ".idea",
    "CMakeFiles",
    "_deps",
    "external",
    "third_party",
    "node_modules",
    "__pycache__",
}

BASE_CSS = """
body {
    margin: 0.6em;
    padding: 0;
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
}

h1.file-title {
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, "Liberation Mono", monospace;
    font-size: 1.05em;
    word-break: break-all;
    border-bottom: 1px solid #888;
    padding-bottom: 0.35em;
    margin: 0 0 0.3em 0;
}

p.file-meta {
    font-size: 0.78em;
    color: #777;
    margin: 0 0 0.9em 0;
}

pre.code-block {
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, "Liberation Mono", monospace;
    font-size: 0.74em;
    line-height: 1.38;
    white-space: pre-wrap;
    word-wrap: break-word;
    overflow-wrap: anywhere;
    margin: 0;
    padding: 0;
    tab-size: 4;
}

.ln {
    color: #888;
    user-select: none;
    -webkit-user-select: none;
    margin-right: 0.6em;
}

/* Subtle, dark-mode-safe Pygments token colors */
.c, .c1, .cm, .cs, .cp { color: #6a9955; font-style: italic; }
.cp { font-style: normal; color: #9b7ede; }
.k, .kd, .kn, .kp, .kr, .kt { color: #3b82f6; font-weight: bold; }
.s, .s1, .s2, .sa, .sb, .sc, .sd, .se, .sh, .si, .sr, .ss { color: #d97706; }
.m, .mb, .mf, .mh, .mi, .mo { color: #10b981; }
.nf, .fm { color: #0284c7; }
.nc { color: #0d9488; font-weight: bold; }
.o, .ow { color: #64748b; }

@media (prefers-color-scheme: dark) {
    .k, .kd, .kn, .kp, .kr, .kt { color: #60a5fa; }
    .s, .s1, .s2, .sa, .sb, .sc, .sd, .se, .sh, .si, .sr, .ss { color: #fbbf24; }
    .m, .mb, .mf, .mh, .mi, .mo { color: #34d399; }
    .nf, .fm { color: #38bdf8; }
    .nc { color: #2dd4bf; }
    .cp { color: #c084fc; }
}
"""


def collect_files(root: Path, extensions: set[str], excludes: set[str]) -> list[Path]:
    """Recursively collect matching source files, pairing .h before .cpp per module."""
    found: list[Path] = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(
            d for d in dirnames if d not in excludes and not d.startswith(".")
        )
        for fname in filenames:
            p = Path(dirpath) / fname
            if p.suffix.lower() in extensions:
                found.append(p)

    # Sort by (parent directory, filename stem, header-before-source, full extension)
    header_exts = {".h", ".hpp", ".hh", ".hxx"}

    def sort_key(p: Path):
        rel = p.relative_to(root)
        is_source = 0 if p.suffix.lower() in header_exts else 1
        return (str(rel.parent).lower(), p.stem.lower(), is_source, p.suffix.lower())

    found.sort(key=sort_key)
    return found


def render_code_html(
    code: str,
    filename: str,
    line_numbers: bool = True,
    use_highlight: bool = True,
) -> str:
    """Render code to XHTML-safe HTML inside a <pre class="code-block">."""
    lines = code.splitlines()
    width = max(3, len(str(max(1, len(lines)))))

    if use_highlight and HAS_PYGMENTS:
        try:
            lexer = get_lexer_for_filename(filename, stripall=False)
        except ClassNotFound:
            lexer = CppLexer(stripall=False)

        formatter = HtmlFormatter(nowrap=True)
        highlighted = highlight(code, lexer, formatter)
        html_lines = highlighted.splitlines()
    else:
        html_lines = [html.escape(line) for line in lines]

    out_lines = []
    for idx, line_html in enumerate(html_lines, start=1):
        if line_numbers:
            ln = f'<span class="ln">{idx:>{width}}</span>'
            out_lines.append(f"{ln}{line_html}")
        else:
            out_lines.append(line_html)

    body = "\n".join(out_lines)
    return f'<pre class="code-block">{body}</pre>'


def make_chapter_xhtml(
    rel_path: str,
    code: str,
    line_numbers: bool,
    use_highlight: bool,
) -> str:
    line_count = len(code.splitlines())
    size_kb = len(code.encode("utf-8")) / 1024.0
    title_esc = html.escape(rel_path)
    code_html = render_code_html(
        code,
        filename=rel_path,
        line_numbers=line_numbers,
        use_highlight=use_highlight,
    )
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE html>
<html xmlns="http://www.w3.org/1999/xhtml" xml:lang="en" lang="en">
<head>
  <meta charset="UTF-8" />
  <title>{title_esc}</title>
  <link rel="stylesheet" type="text/css" href="style.css" />
</head>
<body>
  <h1 class="file-title">{title_esc}</h1>
  <p class="file-meta">{line_count} lines &#183; {size_kb:.1f} KB</p>
  {code_html}
</body>
</html>
"""


def make_nav_xhtml(title: str, chapters: list[tuple[str, str]]) -> str:
    items = "\n".join(
        f'      <li><a href="{href}">{html.escape(label)}</a></li>'
        for href, label in chapters
    )
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE html>
<html xmlns="http://www.w3.org/1999/xhtml" xmlns:epub="http://www.idpf.org/2007/ops" xml:lang="en" lang="en">
<head>
  <meta charset="UTF-8" />
  <title>{html.escape(title)} - Table of Contents</title>
  <link rel="stylesheet" type="text/css" href="style.css" />
</head>
<body>
  <nav epub:type="toc" id="toc">
    <h1>{html.escape(title)}</h1>
    <ol>
{items}
    </ol>
  </nav>
</body>
</html>
"""


def make_toc_ncx(book_id: str, title: str, chapters: list[tuple[str, str]]) -> str:
    nav_points = []
    for idx, (href, label) in enumerate(chapters, start=1):
        nav_points.append(
            f"""    <navPoint id="navPoint-{idx}" playOrder="{idx}">
      <navLabel><text>{html.escape(label)}</text></navLabel>
      <content src="{href}" />
    </navPoint>"""
        )
    nav_xml = "\n".join(nav_points)
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<ncx xmlns="http://www.daisy.org/z3986/2005/ncx/" version="2005-1">
  <head>
    <meta name="dtb:uid" content="{book_id}" />
    <meta name="dtb:depth" content="1" />
    <meta name="dtb:totalPageCount" content="0" />
    <meta name="dtb:maxPageNumber" content="0" />
  </head>
  <docTitle><text>{html.escape(title)}</text></docTitle>
  <navMap>
{nav_xml}
  </navMap>
</ncx>
"""


def make_content_opf(
    book_id: str,
    title: str,
    author: str,
    chapters: list[tuple[str, str]],
) -> str:
    modified = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    manifest_items = [
        '    <item id="nav" href="nav.xhtml" media-type="application/xhtml+xml" properties="nav" />',
        '    <item id="ncx" href="toc.ncx" media-type="application/x-dtbncx+xml" />',
        '    <item id="css" href="style.css" media-type="text/css" />',
    ]
    spine_items = ['    <itemref idref="nav" />']

    for idx, (href, _) in enumerate(chapters, start=1):
        item_id = f"ch_{idx:04d}"
        manifest_items.append(
            f'    <item id="{item_id}" href="{href}" media-type="application/xhtml+xml" />'
        )
        spine_items.append(f'    <itemref idref="{item_id}" />')

    manifest_xml = "\n".join(manifest_items)
    spine_xml = "\n".join(spine_items)

    return f"""<?xml version="1.0" encoding="UTF-8"?>
<package xmlns="http://www.idpf.org/2007/opf" version="3.0" unique-identifier="bookid">
  <metadata xmlns:dc="http://purl.org/dc/elements/1.1/">
    <dc:identifier id="bookid">{book_id}</dc:identifier>
    <dc:title>{html.escape(title)}</dc:title>
    <dc:creator>{html.escape(author)}</dc:creator>
    <dc:language>en</dc:language>
    <meta property="dcterms:modified">{modified}</meta>
  </metadata>
  <manifest>
{manifest_xml}
  </manifest>
  <spine toc="ncx">
{spine_xml}
  </spine>
</package>
"""


CONTAINER_XML = """<?xml version="1.0" encoding="UTF-8"?>
<container version="1.0" xmlns="urn:oasis:names:tc:opendocument:xmlns:container">
  <rootfiles>
    <rootfile full-path="OEBPS/content.opf" media-type="application/oebps-package+xml" />
  </rootfiles>
</container>
"""


def build_epub(
    src_dir: Path,
    output_path: Path,
    title: str,
    author: str,
    extensions: set[str],
    excludes: set[str],
    line_numbers: bool,
    use_highlight: bool,
) -> int:
    files = collect_files(src_dir, extensions, excludes)
    if not files:
        print(f"No matching files found under: {src_dir}", file=sys.stderr)
        return 1

    book_id = f"urn:uuid:{uuid.uuid4()}"
    chapters: list[tuple[str, str]] = []

    with zipfile.ZipFile(output_path, "w") as zf:
        # EPUB spec requires `mimetype` as the first entry, stored uncompressed
        zf.writestr("mimetype", "application/epub+zip", compress_type=zipfile.ZIP_STORED)
        zf.writestr("META-INF/container.xml", CONTAINER_XML, compress_type=zipfile.ZIP_DEFLATED)
        zf.writestr("OEBPS/style.css", BASE_CSS.strip() + "\n", compress_type=zipfile.ZIP_DEFLATED)

        for idx, file_path in enumerate(files, start=1):
            rel_path = file_path.relative_to(src_dir).as_posix()
            href = f"chapter_{idx:04d}.xhtml"
            chapters.append((href, rel_path))

            code = file_path.read_text(encoding="utf-8", errors="replace")
            xhtml = make_chapter_xhtml(
                rel_path=rel_path,
                code=code,
                line_numbers=line_numbers,
                use_highlight=use_highlight,
            )
            zf.writestr(f"OEBPS/{href}", xhtml, compress_type=zipfile.ZIP_DEFLATED)

        zf.writestr(
            "OEBPS/nav.xhtml",
            make_nav_xhtml(title, chapters),
            compress_type=zipfile.ZIP_DEFLATED,
        )
        zf.writestr(
            "OEBPS/toc.ncx",
            make_toc_ncx(book_id, title, chapters),
            compress_type=zipfile.ZIP_DEFLATED,
        )
        zf.writestr(
            "OEBPS/content.opf",
            make_content_opf(book_id, title, author, chapters),
            compress_type=zipfile.ZIP_DEFLATED,
        )

    hl_status = "enabled (Pygments)" if (use_highlight and HAS_PYGMENTS) else "disabled (plain monospace)"
    print(f"Created {output_path} with {len(chapters)} chapters | Syntax highlighting: {hl_status}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Pack C/C++ source files into a mobile-friendly EPUB e-book (1 file = 1 chapter)."
    )
    parser.add_argument(
        "src_dir",
        nargs="?",
        default="../src",
        help="Root directory of the codebase",
    )
    parser.add_argument(
        "-o", "--output",
        default="../build/code.epub",
        help="Output EPUB path (default: <dirname>.epub)",
    )
    parser.add_argument(
        "-t", "--title",
        default=None,
        help="Book title (default: directory name)",
    )
    parser.add_argument(
        "-a", "--author",
        default="Codebase",
        help="Author metadata (default: Codebase)",
    )
    parser.add_argument(
        "-e", "--ext",
        nargs="+",
        default=None,
        help="File extensions to include (e.g. -e .h .cpp .cu)",
    )
    parser.add_argument(
        "--exclude",
        nargs="+",
        default=[],
        help="Additional directory names to skip",
    )
    parser.add_argument(
        "--no-line-numbers",
        action="store_true",
        help="Omit line numbers",
    )
    parser.add_argument(
        "--no-highlight",
        action="store_true",
        help="Disable Pygments syntax highlighting even if installed",
    )

    args = parser.parse_args()
    src_dir = Path(args.src_dir).resolve()
    if not src_dir.is_dir():
        print(f"Error: {src_dir} is not a directory.", file=sys.stderr)
        return 1

    title = args.title or f"{src_dir.name} Source Code"
    output_path = Path(args.output) if args.output else Path(f"{src_dir.name}.epub")

    if args.ext:
        extensions = {e.lower() if e.startswith(".") else f".{e.lower()}" for e in args.ext}
    else:
        extensions = set(DEFAULT_EXTENSIONS)

    excludes = DEFAULT_EXCLUDES | set(args.exclude)

    return build_epub(
        src_dir=src_dir,
        output_path=output_path,
        title=title,
        author=args.author,
        extensions=extensions,
        excludes=excludes,
        line_numbers=not args.no_line_numbers,
        use_highlight=not args.no_highlight,
    )


if __name__ == "__main__":
    raise SystemExit(main())
