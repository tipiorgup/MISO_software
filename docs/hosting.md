# Hosting these docs

The site is built with MkDocs and the Read the Docs theme.

## Files

```
mkdocs.yml            site settings and menu
.readthedocs.yaml     build settings for readthedocs.org
docs/                 one Markdown file per page
docs/requirements.txt build dependency
```

## Preview on your computer

```bash
pip install -r docs/requirements.txt
mkdocs serve
```

Open the local address that MkDocs prints.

## Publish on Read the Docs

1. Commit the files above to the default branch of the repository.
2. Sign in at readthedocs.org with GitHub.
3. Import `tipiorgup/MISO_software`.
4. Every push then rebuilds the site.

The free Community service is meant for public repositories like this one. See
[pricing](https://www.readthedocs.io/pricing/).

## Keeping pages correct

| You change | Update page |
|------------|-------------|
| a flag in `module_B.py` | `cli.md` |
| a YAML key | `yaml.md` |
| a CSV column | `outputs.md` |
| a default in `constants.py` | `constants.md` |
| printed text parsed by the GUI | `gui.md` |
