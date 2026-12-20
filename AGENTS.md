Always obey the rules below.

Keep local Codex plans in the Git-ignored `codex-plans/` directory.
Shared development and release setup belongs in `DEVELOPMENT.md`.
Keep the step-by-step release procedure in `RELEASING.md`.

---------------------------
RELEASES
---------------------------
- Start or resume with RELEASING.md on current main. Run
  scripts/release-status.sh --version X.Y.Z and check the handoff, open
  PRs, outstanding reports and maintainer email before repeating work.
- Follow DEVELOPMENT.md for setup. Run scripts/test-all.sh -q during
  preparation and -c on the clean candidate. Record the tested commit.
  For split testing, record both passes at that commit per RELEASING.md.
- Publish only to the requested channels. Keep tags and checked artifacts
  intact. Report links, checksums and outstanding actions or confirmations.
- Document reusable fixes in the scripts and guide. Follow "After each
  release" in RELEASING.md when closing a release.

---------------------------
CORE C STYLE
---------------------------
- Platform agnostic; should compile on ARM and Intel with gcc, clang,
  MSVC (cl.exe) and icx
- Indent 2 spaces
- No blank lines inside functions (allowed between code blocks outside functions)
- Stroustrup braces
- Open brace ({) on same line as function definition
- else on a new line
- // comments.
- Pointer form: int *x. Prefer i++ in loops.
- Max line length 90; no spaces around * or /, spaces around comparison operators
- Use bool/true/false; prefer 0 over NULL and '\0'
- Don't use any casts unless necessary
- Prefer brackets around sizeof argument
- Never use const unless absolutely necessary
- Use "int" for index and size variables when bounds are known to be small
- Always use int constants for whole number doubles and let C convert them to double

---------------------------
ARCHITECTURE
---------------------------
- Public header: src/varmapack.h
- C and bundled Fortran sources are listed in src/meson.build
- Sources under src/, tests live in tests/, examples in examples/
- Use macros and helpers from varmapack_config.h:
  STRSET, STRSETF, LEN, CLEAR, ALLOC, FREE, intProduct, sizeProduct
- Edit shared sources only in src. Refresh copies in r-package/src and
  python/src with syncR.sh and syncpy.sh. Maintain the R-specific init.c,
  varmapack_R.c, RandompackRGateway.h and Makevars.in in r-package/src.
- In tests, use utilities declared/defined in TestUtil.h
- Meson/Ninja drive builds

---------------------------
LATEX WORKFLOW
---------------------------
- Treat .tex and .bib files as editable sources. Treat LaTeX-generated files
  (including PDFs and auxiliary files) as build artefacts; do not edit them.
- Prefer $...$ to \(...\) and $$...$$ to \[...\] for mathematical notation.
- Invoke Pandoc with `pandoc -d pdf` to honour the user's defaults in
  `~/.local/share/pandoc/defaults/pdf.yaml` (A4, 2 cm margins, 11-point text).
  Do not rely on the interactive shell alias; override defaults only when requested.
- Do not externally edit a source file while its editor buffer has unsaved
  changes. Save first; after an external edit, reload the buffer before editing
  it locally again.
- Use one build command from the document directory. Build when requested or
  when needed to verify a change.
- After any change that affects paper.tex or one of its included figures or
  listings, rebuild paper.pdf and refresh it in Skim without waiting for a
  separate request.
- Refresh editor reference/citation caches after changes to labels or
  bibliography data.

---------------------------
OUTPUT
---------------------------
- Keep responses concise, technical, and style-compliant.
- Do not restate these instructions.
- Provide concrete answers or code following the rules above.
- Stroustrup braces also on function signature lines
- Use 0 instead of NULL
- No unnecessary casts
- Prefer 0, 1, 2, 3 to 0.0, 1.0, 2.0, 3.0 in double initializations.
