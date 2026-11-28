# le-schwa.github.io

Personal academic website of Leander Schwarzmeier. Plain HTML, CSS and JavaScript, no build step.

```
index.html          page content
css/style.css       layout and colours (design tokens at the top)
js/hero.js          animated host–microbe point process in the header (simulated)
assets/portrait.jpg portrait
assets/plates/      research figures (currently simulated placeholders)
```

## Publish on GitHub Pages

1. Create a public repository named `le-schwa.github.io`.
2. Upload these files so that `index.html` sits at the top level.
3. Settings → Pages → Source: "Deploy from a branch", branch `main`, folder `/ (root)`.
4. The site appears at https://le-schwa.github.io after a minute or two.

## Common edits

- Replace a research figure: overwrite the matching file in `assets/plates/` (3:2 aspect ratio works best).
- Paper and poster links: search `index.html` for `TODO`.
- Colours: change the variables in the `:root` block of `css/style.css`.
- Animation speed or model parameters: see the top of `js/hero.js`.
- Preview locally: run `python3 -m http.server` in this folder and open http://localhost:8000.
