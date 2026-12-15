# Archived: 0.5.0a3 browser upload instructions

> Maintainers only. These instructions and companion files describe the 3 October 2026 snapshot. **Do not use them for 0.5.0a4.** For current user instructions, see [Installation](INSTALLATION.md).

Use this guide to update [FuNLR](https://github.com/meyer-1556/FuNLR) to **0.5.0a3**. The companion web-upload archive contains the complete source tree in numbered batches of at most 90 files. Its manifests and guide stay on your computer; upload only the contents of the batch folders. Uploading a ZIP into the repository does not extract source files.

## 1. Extract and create a branch

1. Extract `FuNLR-0.5.0a3-web-upload.zip` on your computer. Open the extracted folder containing `batch-01`, the other batches, `release-assets/`, `UPLOAD_MANIFEST.json` and `DELETE_MANIFEST.json`.
2. In Finder, press **Command–Shift–period** to show hidden files. Keep them visible throughout the uploads.
3. Sign in to GitHub and open [the repository](https://github.com/meyer-1556/FuNLR). Select the actual `main` branch.
4. Open the branch selector, type `alpha/maintenance-0.5.0a3`, and select **Create branch … from main**. If this name already exists, create a fresh branch from current `main` with an unused name.
5. Confirm the new branch is selected before making any changes. Keep all deletions and uploads on this branch until review is complete.

## 2. Delete retired files on the new branch

**This step is required.** Uploads replace matching paths but do not remove files absent from the new snapshot. Delete these 11 paths if they are present:

```text
docs/MODEL_SNAPSHOT.json
examples/demo/DATA_LICENSES.md
examples/demo/PROVENANCE.json
examples/demo/annotation.gff3
examples/demo/config.yaml
examples/demo/db/nbd.hmm
examples/demo/db/pfam_mini.hmm
examples/demo/emapper.annotations
examples/demo/genome.fa
examples/demo/proteins.faa
scripts/sync_public_demo.py
```

1. For the shortest route, open `examples/demo`, choose the directory's **… → Delete directory** control, and commit on the new branch. This removes all nine duplicate assets and its old README. The uploads in Step 3 restore the replacement README.
2. Open `docs/MODEL_SNAPSHOT.json`, choose **… → Delete file**, and commit on the same branch. Repeat for `scripts/sync_public_demo.py`. A path already absent needs no further action.
3. Confirm `nlr_discovery.txt` remains absent. It is not included in this package.

The canonical demo, provenance and licensing remain in `src/funlr/data/public_sequences/`; the model snapshot remains in `src/funlr/data/model_snapshot.json`. Deletion affects the current branch tree and does not erase earlier commits. See [GitHub's deletion instructions](https://docs.github.com/en/repositories/working-with-files/managing-files/deleting-files-in-a-repository).

## 3. Upload every batch at the repository root

1. Return to the **repository root** on the new branch. Choose **Add file → Upload files**.
2. Drag the **contents** of `batch-01` into the upload area. Do not drag the batch folder itself or the enclosing release folder.
3. Check the preview paths: they must start with the intended root filename or a directory such as `src/`, `docs/`, `tests/` or `.github/`. No path should start with `batch-01/` or `FuNLR-0.5.0a3-web-upload/`.
4. Include `.github/`, `.gitignore` and `.dockerignore` when present. These six hidden files supply CI, issue templates and build exclusions. Showing hidden files in Finder is necessary to select the root dotfiles.
5. Commit directly to the new branch with a message such as `Update portable alpha source, batch 1`.
6. Return to the repository root and repeat for **every** remaining numbered batch. Repeated directory names across batches are expected; the individual paths differ. Do not upload `release-assets/` or the companion guides/manifests as root repository files.
7. Check the resulting source paths against `UPLOAD_MANIFEST.json` and confirm every entry in `DELETE_MANIFEST.json` is absent.

The batches stay below GitHub's limits of 100 files per browser upload and 25 MiB per file. Browser uploads do not apply `.gitattributes` transformations. See [GitHub's upload instructions](https://docs.github.com/en/repositories/working-with-files/managing-files/adding-a-file-to-a-repository).

## 4. Check the complete branch

1. Open `README.md`: it should identify **0.5.0a3** and the N-terminal **effector domain**.
2. Confirm `src/`, `tests/`, `docs/`, `examples/`, `pyproject.toml`, `install.py`, `.gitignore`, `.dockerignore`, and these four `.github` files are present:

   ```text
   .github/ISSUE_TEMPLATE/bug_report.md
   .github/ISSUE_TEMPLATE/feature_request.md
   .github/workflows/tests.yml
   .github/workflows/apptainer.yml
   ```

3. Confirm `examples/demo/` contains only the replacement README and no `db/` directory. The new script is `scripts/update_public_demo_manifest.py`.
4. Open **Actions** and review the checks for the final, complete commit. Intermediate deletion/upload commits may fail because their trees are incomplete. Local validation does not establish hosted-CI success; resolve final-commit failures before merging. The Apptainer workflow is available for manual dispatch.

## 5. Review and merge

1. Open **Pull requests → New pull request**. Choose base `main` and compare your new branch.
2. Use a title such as `Simplify the portable alpha and release 0.5.0a3`. Review the complete diff, including retired files and restored hidden files.
3. After the source review and applicable checks pass, merge using the available merge control. Follow any branch review rules.
4. Return to `main`, confirm the updated README and complete tree, and check the merged commit's Actions results.

The repository is already public; no visibility change is needed. Confirm it remains readable in a signed-out or private browser window.

## 6. Create the named alpha prerelease

1. Open **Releases → Draft a new release**. Create tag `v0.5.0a3` with **Target: main**, after confirming it contains the completed update. If the tag exists, inspect its commit rather than reusing a tag aimed at a partial or older tree.
2. Set the title to **FuNLR 0.5.0a3 — portable alpha**. Paste the companion `RELEASE_NOTES.md` into the description and preview its links.
3. From the extracted package's `release-assets/` folder, attach `FuNLR-0.5.0a3-repository.zip`, `funlr-0.5.0a3-py3-none-any.whl`, `funlr-0.5.0a3.tar.gz`, and `RELEASE_SHA256SUMS.txt`. Keep the web-upload ZIP, upload/deletion manifests and delivery bookkeeping off the release page. GitHub also generates source archives from the tag.
4. Select **This is a pre-release**. Save a draft while checking the tag target, notes and assets, then choose **Publish release**. If immutable releases are enabled, attach all intended assets before publishing.
5. Visit the release while signed out and download an attachment to confirm access and the **0.5.0a3** filename/version.

See [GitHub's release instructions](https://docs.github.com/en/repositories/releasing-projects-on-github/managing-releases-in-a-repository). The validation record describes software and installation checks and their limits; retain those distinctions in release notes.
