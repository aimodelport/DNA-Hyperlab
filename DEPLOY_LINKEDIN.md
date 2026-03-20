# Publish DNA HyperLab (LinkedIn Ready)

Use this quick flow to publish your project so anyone can open it from one link.

## 1) Create a GitHub repo
- Go to GitHub and create a new public repo (example: `dna-hyperlab`).
- Upload these files:
  - `index.html`
  - `styles.css`
  - `web_app.js`
  - `README.md`
  - `dna_analyzer.py`
  - `dna_3d_model.py`
  - `requirements.txt`
  - `dna_helix.png`

## 2) Enable GitHub Pages
- Open repo Settings -> Pages.
- Source: `Deploy from a branch`.
- Branch: `main` (or `master`) and folder `/ (root)`.
- Save.

After 30-90 seconds, your public site will be live at:

`https://<your-github-username>.github.io/<repo-name>/`

## 3) Put this on LinkedIn
Use a post like:

> Built **DNA HyperLab**, an interactive DNA analysis platform with six-frame translation, ORF detection, motif and restriction-site scanning, and a dynamic helix model.  
> Live demo: `<your-pages-url>`  
> Source code: `<your-github-repo-url>`

## 4) Optional: export a zip for sharing
Run:

```bash
cd "/Users/casonmayo/Documents/DNAAnalysis"
./package_share.sh
```

This creates `DNAHyperLab-share.zip`.
