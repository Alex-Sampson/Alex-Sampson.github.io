---
published: false
---
# Research desk

- Keep the existing dashboard layout and site typography. Keep the site navigation, AS home link, course downloads, presentations and deployment workflow intact.
- The application and reference data are public. Never check in private notes, meeting records, unpublished drafts, credentials or personal exports. Indexing directives do not provide access control. Keep analytics off this page.
- Use stable IDs and migrate stored formats explicitly. Browser state is local to the origin. Keep edits and exports in the browser.
- Keep mathematics independent of rendering. Test invariants and failure cases, state conventions and limits, and include keyboard controls, reduced motion, descriptive labels and numerical output for figures.
- Run `node --test research/desk/_tests/*.mjs` from the repository root. Preview with `bundle exec jekyll serve --host 127.0.0.1` at `/research/desk/`. Also test with `--baseurl /academic-preview`. Verify the generated output excludes this file, tests and internal Markdown. Check navigation, local storage and Markdown download.
