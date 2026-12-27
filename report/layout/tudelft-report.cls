\NeedsTeXFormat{LaTeX2e}
\ProvidesClass{layout/tudelft-report}[2026/12/27 TU Delft report class, cut down from the AE2111-I B04 work package version]
\LoadClass[10pt, oneside]{book}

%% Mathematics and symbols
\RequirePackage{amsmath,amssymb,mathtools,bm}
%% Tables
\RequirePackage[table]{xcolor}
\RequirePackage{tabularx,booktabs,multirow,colortbl,longtable,array}
%% Layout
\RequirePackage{enumitem}
\RequirePackage{geometry}
\RequirePackage{titlesec}
\RequirePackage{titletoc}
\RequirePackage{fancyhdr}
\RequirePackage[final]{microtype}
\RequirePackage[nottoc]{tocbibind}
\RequirePackage{xspace,etoolbox,afterpage}
%% Figures
\RequirePackage{graphicx,float,tikz,wrapfig}
%% Other
\RequirePackage{siunitx}
\RequirePackage{fontspec}
\RequirePackage{url}
\RequirePackage[labelfont=bf,justification=centering]{caption}
\RequirePackage[numbers,sort&compress]{natbib}
\RequirePackage[hidelinks]{hyperref}
\RequirePackage[ruled]{algorithm2e}
\RequirePackage{listings}

\usetikzlibrary{calc, shapes.misc, shapes.geometric, arrows, arrows.meta, fit, positioning, chains, patterns, backgrounds}

%% Page geometry and margins (as in the work packages)
\geometry{a4paper, hscale=0.87, vscale=0.9}

\input{styling.tex}

%% Title, author
\renewcommand{\title}[1]{\def\@title{#1}\hypersetup{pdftitle={#1}}}
\renewcommand*{\author}[2][]{\def\@author{#2}\hypersetup{pdfauthor={#2}}}
\newcommand*\subtitle[1]{\def\@subtitle{#1}}
\newcommand*\coverheader[1]{\def\@coverheader{#1}}

% Uppercase \autoref names
\AtBeginDocument{%
  \def\sectionautorefname{Section}%
  \def\chapterautorefname{Chapter}%
  \let\subsectionautorefname\sectionautorefname
  \let\subsubsectionautorefname\sectionautorefname
  \def\equationautorefname{Equation}%
  \def\algorithmautorefname{Algorithm}%
  \def\lstlistingautorefname{Listing}}

%% Fonts. Fallbacks are only used when a font is missing on the compiling machine.
\IfFontExistsTF{Arial}{\def\reportfont{Arial}}{\def\reportfont{Liberation Sans}}
\setmainfont{\reportfont}
\setsansfont{\reportfont}
\IfFontExistsTF{Courier New}{\setmonofont{Courier New}[Scale=0.92]}{\setmonofont{Liberation Mono}[Scale=0.85]}
\IfFileExists{layout/tudelft/TUDelft-UltraLight.ttf}
  {\newfontfamily\tudtitlefamily[Path=layout/tudelft/]{TUDelft-UltraLight.ttf}}
  {\newfontfamily\tudtitlefamily{\reportfont}}
\def\largetitlestyle{\tudtitlefamily}
\def\titlestyle{\normalfont}

%% Digits in formulas in the text font, so that numbers in tables match
\AtBeginDocument{\count255=`0 \loop\ifnum\count255<`: \mathcode\count255=\numexpr"7000+\count255\relax \advance\count255 by 1 \repeat}

%% Floats: allow large figures on text pages, start float pages at the top
\renewcommand{\topfraction}{0.9}\renewcommand{\bottomfraction}{0.8}\renewcommand{\textfraction}{0.07}\renewcommand{\floatpagefraction}{0.85}
\setcounter{topnumber}{3}\setcounter{totalnumber}{5}
\setlength{\@fptop}{0pt}

%% Headings
\titleformat{\chapter}[hang]
    {\raggedright\normalfont\mdseries\upshape\fontsize{30}{36}\selectfont}
    {\thechapter}{0.6em}{}
\titlespacing*{\chapter}{0pt}{0pt}{0.8\baselineskip}
\titleformat{\section}{\Large\titlestyle\bfseries}{\thesection.}{5pt}{}
\titlespacing*{\section}{0pt}{\baselineskip}{0pt}
\titleformat{\subsection}{\large\titlestyle\bfseries}{\thesubsection.}{5pt}{}
\titlespacing*{\subsection}{0pt}{\baselineskip}{0pt}
\titleformat{\subsubsection}{\titlestyle\bfseries}{}{0pt}{}
\titlespacing*{\subsubsection}{0pt}{\bigskipamount}{0pt}

%% Table of contents
\dottedcontents{chapter}[1.5em]{\vspace{0.5\baselineskip}\titlestyle\bfseries}{1.5em}{0pc}
\dottedcontents{section}[3.8em]{\titlestyle}{2.3em}{8pt}
\dottedcontents{subsection}[7em]{\titlestyle}{3.2em}{8pt}
\setcounter{tocdepth}{1}

%% Headers and footers
\fancypagestyle{plain}{\fancyhf{}\renewcommand*\headrulewidth{0pt}\fancyfoot[C]{\thepage}}
\fancyhf{}
\fancyhead[R]{\titlestyle\thepage}
\fancyhead[L]{\titlestyle\nouppercase{\rightmark}}
\renewcommand*\headrule{{\color{primary}\hrule\@height\headrulewidth\@width\headwidth}\vskip-\headrulewidth}
\setlength{\headheight}{13pt}
\pagestyle{fancy}

%% Cover page
\input{frontmatter/coverpage}

%% Spacing
\emergencystretch=1em
\AtBeginEnvironment{thebibliography}{\setlength{\itemsep}{6pt}}
\setlist{itemsep=-2pt}
\setlength{\footnotesep}{9pt}
\interfootnotelinepenalty=10000
\renewcommand\footnoterule{{\color{primary}\hrule}}
\RequirePackage[skip=\medskipamount]{parskip}
\renewcommand{\arraystretch}{1.2}
