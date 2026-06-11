# AndreaPaglia.github.io

Personal portfolio site, live at [andreapaglia.github.io](https://andreapaglia.github.io/).

Static HTML/CSS/JS, hosted on GitHub Pages. Tailwind CSS is compiled ahead of time — after changing classes in `index.html`, rebuild the stylesheet:

```sh
npm install
npm run build:css   # or watch:css while developing
```

The generated `assets/css/tailwind.css` is committed so the site deploys with no build step.
