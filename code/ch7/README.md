# Exporting a notebook to PDF

Jupyter's `nbconvert` utility turns a notebook into a PDF report. It needs a LaTeX
installation:

```
jupyter nbconvert van_der_waals_EOS.ipynb --to pdf --no-prompt
```

`--no-prompt` drops the `In [ ]:` labels beside the code cells. Without LaTeX, use
`--to html` instead and print the page from a browser.
