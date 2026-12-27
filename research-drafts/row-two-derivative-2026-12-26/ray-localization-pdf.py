"""Rebuild the reading copy from the three proofs with Pandoc and Tectonic."""
from pathlib import Path
import subprocess
import shutil

here = Path(__file__).resolve().parent
out = here / ".build"
out.mkdir(exist_ok=True)
url = "https://github.com/Jason1649/Math/blob/main/research/schur-idempotent-norms/"
files = ["ray-localization.md", "ray-envelope.md", "ray-switching.md"]
header = r"""\documentclass[11pt,reqno]{amsart}
\usepackage[letterpaper,margin=1in]{geometry}
\usepackage[T1]{fontenc}
\usepackage{lmodern,amssymb,mathtools,microtype,booktabs,xcolor}
\definecolor{link}{RGB}{8,75,102}
\usepackage[colorlinks=true,linkcolor=link,citecolor=link,urlcolor=link]{hyperref}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\hypersetup{pdftitle={Rigidity and the last active singleton on a Schur incidence ray}}
\emergencystretch=2em
\title[Rigidity and the last active singleton]{Rigidity and the last active singleton\\on a Schur incidence ray}
\date{Research note}
\begin{document}
\begin{abstract}
We bound the influence of distant price errors on an incidence ray,
uniformly through the free-singleton transition. One block of small
relative singleton masses forces the future into the geometric
neighborhood. For the lower fork records we give an explicit cutoff
by comparing all earlier cuts. We then allow independent changes of
weight on the entire spine of a grounded end. The norm is locally
$C^{1,1}$, and the leading cost of a change of active set is a finite
quadratic optimization. Switches cannot accumulate along a real
analytic path of weights.
\end{abstract}
\maketitle
\setcounter{tocdepth}{1}
\tableofcontents
"""
body = []
for name in files:
    text = subprocess.check_output(
        ["pandoc", "-f", "markdown+tex_math_dollars", "-t", "latex", "--wrap=none", name],
        text=True, cwd=here)
    body.append(text.replace(r"\href{", r"\href{" + url))
tex = out / "ray-localization.tex"
tex.write_text(header + "\n\\clearpage\n".join(body) + "\n\\end{document}\n")
subprocess.run(["tectonic", tex.name], cwd=out, check=True)
shutil.copyfile(tex.with_suffix(".pdf"), here / "ray-localization.pdf")
