# alienzj.org

Personal site of **Jie Zhu (alienzj)** — microbiome informatics, reproducible
pipelines, field notes from Shenzhen to Umeå, and the HeyOS documentation
browser.

Built with [Astro 6](https://astro.build/), MDX, content collections, and a
private-git submodule for the dotfiles documentation.

## Stack

- Astro + MDX content collections
- Static output, deployed to GitHub Pages
- `src/content/dotfiles` → private `alienzj/dotfiles` submodule
- `src/content/blog` → Markdown/MDX posts with inline SVG figures
- `src/content/gallery` → YAML metadata for the photo/colour-study gallery
- Sharp image optimization via `astro:assets`

## Local Development

```bash
npm install
npm run dev       # http://localhost:4321
npm run build     # production build into dist/
npm run preview   # preview the production build
```

Node.js 22.12+ is required.

## Dotfiles Submodule

The documentation browser reads directly from the private dotfiles repository:

```bash
git submodule update --init --recursive
git submodule update --remote src/content/dotfiles
```

The GitHub Actions workflow expects a repository secret named
`DOTFILES_TOKEN`: a fine-grained personal access token with **Contents:
Read-only** access to `alienzj/dotfiles`. Without it, the submodule checkout
fails in CI.

The public docs surface intentionally excludes `CHECK.md` and
`github-student.md` (private operational notes) and the duplicate
`CLAUDE.md`/`GEMINI.md` symlinks. `AGENTS.md` is the canonical agent guide.

## Site Sections

- `/` — editorial homepage with the DNA/culture-dish hero, selected projects,
  field notes, and latest writing.
- `/about` — ORCID-backed profile: current appointment, previous positions,
  education, selected publications, and links.
- `/gallery` — field notes from Shenzhen and Umeå. Seed entries are CSS colour
  studies; real photographs can be added without changing the layout.
- `/blog` — technical writing and research notebooks.
- `/dotfiles` — the HeyOS documentation browser, generated from the submodule.
- `/cv` — a print-friendly CV aligned with the ORCID record.
- `/tags/[tag]` — archive pages for blog tags.

## Adding Gallery Photos

1. Put the image under `src/assets/gallery/`.
2. Add a YAML entry under `src/content/gallery/`:

```yaml
title: First snow
category: Sweden
location: Umeå, Sweden
date: 2026-12-14
image: ../../assets/gallery/first-snow.jpg
alt: A snow-covered birch tree outside the lab.
caption: The first proper snow of the season.
featured: true
order: 10
```

The gallery prefers `image` when present and falls back to the generated
`art` colour study. The homepage previews the first three entries by `order`.

## Deployment

Pushes to `main` deploy to GitHub Pages via `.github/workflows/deploy.yml`.
The workflow checks out submodules recursively using `DOTFILES_TOKEN`.

## ORCID

Jie Zhu — [0000-0002-5789-6296](https://orcid.org/0000-0002-5789-6296)

## Credit

The original Astro layout was based on the [Bear Blog](https://github.com/HermanMartinus/bearblog/)
theme and has since been redesigned for this site.
