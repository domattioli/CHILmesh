# Put a release on Zenodo with a picture

`.github/workflows/zenodo-release.yml` puts each release on Zenodo with its source archive and a picture. Zenodo shows the picture as the preview. The workflow does nothing on a release until the repository variable `ZENODO_UPLOAD` is `true`.

## Once per repository

1. Make a Zenodo token with the scopes `deposit:write` and `deposit:actions`. Save it as the GitHub Actions secret `ZENODO_TOKEN`.
2. Switch off CHILmesh in Zenodo under Account, GitHub. Otherwise each release gets two records.
3. Set the repository variable `ZENODO_UPLOAD` to `true`.

## For each release

1. Before the tag, add the picture as `zenodo/images/vX.Y.Z.jpg` (or `.png`). Without it, Zenodo shows the archive.
2. Set the version and the text in `.zenodo.json`. The version is the tag without the `v`: `2.0.0` for `v2.0.0`.
3. Publish the GitHub release. The workflow does the rest.

## First release, or any release you want to test first

Leave `ZENODO_UPLOAD` unset, but do switch off the Zenodo link. After the GitHub release is out:

1. Run the workflow **Zenodo** by hand with the mode `release-test` and the new tag. It makes a draft on Zenodo, checks it and deletes it.
2. If that passes, run it again with the mode `release-publish`.

The tag without its `v` must equal the version in `.zenodo.json` on the branch you run it from.

A published version on Zenodo cannot be deleted.

## Correct the citation of a published version

Set the "Cite as" line in `.zenodo.json`, with initials before the last name and without dots or spaces: `DO Mattioli`. Then run the workflow with the tag and the mode `cite-test`, and after that `cite-publish`. The tag can be any version that is on Zenodo. Only the form of the initials in that line changes: the workflow stops if the authors differ. The version keeps its DOI and its files.
