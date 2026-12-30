---
published: false
---
# Research desk

- Keep the existing dashboard layout and site typography. Keep the site navigation, AS home link, course downloads, presentations and deployment workflow intact.
- The application and reference data are public. Never check in private notes, meeting records, unpublished drafts, credentials or personal exports. Indexing directives do not provide access control. Keep analytics off this page.
- Use stable IDs and migrate stored formats explicitly. Browser state is local to the origin. Keep edits and exports in the browser.
- Keep mathematics independent of rendering. Test invariants and failure cases, state conventions and limits, and include keyboard controls, reduced motion, descriptive labels and numerical output for figures.
- Run `node --test research/desk/_tests/*.mjs` from the repository root. Preview with `bundle exec jekyll serve --host 127.0.0.1` at `/research/desk/`. Also test with `--baseurl /academic-preview`. Verify the generated output excludes this file, tests and internal Markdown. Check navigation, local storage and Markdown download.

## Stored format

- State is version 2 under the original key. `migrate()` in store.js accepts version 1 and rejects anything ambiguous or newer without touching the stored bytes. The first save keeps the exact version 1 text under `:before-v2`. Loading and restoring use the same check, so whatever loads can be restored. Change the version and add a migration when a field becomes required. `_tests/legacy-v1.json` is synthetic.
- Reading notes stay free-form. Threads, sources, meetings and any later structure must stay optional.
- `:before-restore` holds the last replaced copy and each `:unsaved:` key holds work one tab could not save. Never share those keys between tabs, and never treat a started download as a completed one.
- localStorage has no atomic compare-and-write. Keep the revision check and the wording that says so.
- Excluded notes and their threads stay out of the brief. A passage copied to the brief is a separate entry, keeps its `from` paper and is flagged if that note is excluded.
- In the lag lab, report distances to the reference separately from the distance between the two signatures. Limit claims to the sampled example.
