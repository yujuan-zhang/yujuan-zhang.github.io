# Blog collections

The homepage uses a four-column image/title/excerpt feed, with categories in the native Quarto Blog navbar dropdown.

The homepage reads one English source per dated article folder (`index.qmd`, then `index.md`). Chinese editions are linked from the same card; incomplete folders, audit reports and draft articles are excluded.

Five primary collections are assigned in `classification.json`. A new article may instead set `primary-category` in its English front matter to one of: `sequencing`, `machine-learning`, `statistics`, `workflows`, `notes`.

After writing a new article:

1. Add its folder name to exactly one collection in `classification.json`, or set `primary-category`.
2. Keep its title, description, first image / `image`, and optional Chinese source accurate.
3. From the repository root, run `python3 blog/_catalog/build_catalog.py`.
4. Render normally with Quarto. The project pre-render hook also refreshes the catalog; an unclassified post causes a clear error rather than silently disappearing.

`build_catalog.py --check` checks that the generated `home.html` and `catalog.json` are current without writing. It uses the Python standard library. Search tags are derived from article text; primary classifications are explicit.

`home.html` contains the static content. `catalog.css` is scoped to the blog homepage. `catalog.js` adds topic filtering, bilingual keyword search, sort order, URL state and incremental loading. Without JavaScript all article cards remain visible and reading paths still expand natively.

Reading paths are editorial sequences in `ROUTES` in the generator. They do not create duplicate article entries. Post directories and public article URLs are unchanged.

`blog-preview.html` at the project root is a lightweight local preview with the same catalog, CSS and JavaScript. It is generated separately for review, not a publication step. Local links to older posts that have no standalone HTML use their existing public URLs in this preview only; the Quarto homepage retains normal relative publication paths.

No `_site/` output is needed to use this local preview.

## Cover choices

`covers.json` overrides the default front-matter image or first article figure. Use a relative path within that article directory, and `fit: "contain"` for scientific plots or `fit: "cover"` for illustration/photo thumbnails. The choices were reviewed against a contact sheet of 79 existing images. A coordinate illustration was added only for the article that had no image. Scientific plots are not cropped or recolored.
