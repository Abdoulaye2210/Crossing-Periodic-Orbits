# Tables of the paper

> A. Thiam, *Computer-assisted proofs with certified itineraries and Floquet multipliers for crossing periodic orbits of piecewise-smooth systems*, preprint, 2027.

This page shows the 14 numbered tables of the paper. Each of them is also a CSV file in `csv/`, with plain names and numbers such as `2.8e-13`; the words of the orbits
are to be read as text there, since some of them begin with the digit 0. The files `tab_*.tex`, `numbers.tex` and `printed_tables.tex` are the LaTeX tables.
The tables are published under the license [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Table 1

Main notation. [CSV](csv/table_01_notation.csv)

| symbol | meaning |
|---|---|
| H(κ,s), Σ | hyperplane {u<sub>κ</sub>=s}; switching set |
| R<sub>σ</sub>, I<sub>σ</sub>, g<sup>σ</sup> | region, its defining triples, its vector field |
| M, (σ<sub>1</sub>,…,σ<sub>M</sub>), H<sub>j</sub>=H(κ<sub>j</sub>,s<sub>j</sub>) | number of segments, itinerary, switching hyperplanes |
| γ<sub>j</sub>, τ<sub>j</sub>, q<sub>j</sub>, τ | arcs, durations, switching points, period |
| S<sub>j</sub>, P | number of pieces of the segment j, number of all pieces |
| j(p), γ<sup>p</sup> | segment that contains the piece p, arc on the piece p |
| θ<sub>j</sub>, λ<sub>j</sub>, a<sup>p</sup><sub>i</sub> | coordinates of q<sub>j</sub> in H<sub>j</sub>, half the duration of a piece, Chebyshev coefficients |
| ν, ω<sub>k</sub>, ℓ<sup>1</sup><sub>ν</sub> | weight ν=2, weights ω<sub>0</sub>=1, ω<sub>k</sub>=2ν<sup>k</sup>, weighted ℓ<sup>1</sup> space |
| X, C, Π<sub>m</sub>, X<sub>m</sub>, N | space of unknowns, its components, projection, its range, N=dim X<sub>m</sub> |
| F, F<sub>m</sub> | zero-finding map, its Galerkin projection |
| A<sub>m</sub>, A†, A | approximate inverse of DF<sub>m</sub>(x̄); approximations of DF(x̄) and of its inverse (Section 4.1) |
| Y, Z<sub>0</sub>,…,Z<sub>3</sub>, p(r) | bounds of Theorem 4.2, radii polynomial (4.3) |
| r<sub>min</sub>, r<sub>max</sub> | radii at which p(r)<0 is verified |
| U<sub>j,l</sub>, L<sub>j</sub> | boxes of the itinerary certificate, their number |
| P, μ, M | return map, Floquet multipliers, product of matrix exponentials |

## Table 2

Filippov system (1.1): data of the proofs, with one column for each orbit. Truncation order $m$, number $N$ of unknowns, bounds of Theorem 4.2, radii with $\mathsf{p}(r_{\min})<0$ and $\mathsf{p}(r_{\max})<0$, and numbers of boxes of the itinerary certificate on the two arcs. [CSV](csv/table_02_filippov_proofs.csv)

|   | Γ<sub>0</sub> | Γ<sub>1</sub> | Γ<sub>2</sub> | Γ<sub>3</sub> |
|---|---|---|---|---|
| truncation order m | 24 | 24 | 32 | 64 |
| unknowns N | 100 | 100 | 132 | 260 |
| Y | 2.8·10<sup>−13</sup> | 5.3·10<sup>−14</sup> | 3.1·10<sup>−13</sup> | 5.6·10<sup>−13</sup> |
| Z<sub>0</sub> | 2.2·10<sup>−12</sup> | 2.8·10<sup>−12</sup> | 2.7·10<sup>−11</sup> | 3.0·10<sup>−10</sup> |
| Z<sub>1</sub> | 0.535 | 0.471 | 0.316 | 0.155 |
| Z<sub>2</sub> | 5.0·10<sup>2</sup> | 1.9·10<sup>3</sup> | 4.7·10<sup>3</sup> | 3.8·10<sup>3</sup> |
| Z<sub>3</sub> | 7.0·10<sup>−3</sup> | 2.2·10<sup>−1</sup> | 2.7·10<sup>−1</sup> | 1.1·10<sup>−1</sup> |
| r<sub>min</sub> | 5.9·10<sup>−13</sup> | 1.1·10<sup>−13</sup> | 4.5·10<sup>−13</sup> | 6.7·10<sup>−13</sup> |
| r<sub>max</sub> | 9.3·10<sup>−4</sup> | 2.7·10<sup>−4</sup> | 1.4·10<sup>−4</sup> | 2.2·10<sup>−4</sup> |
| boxes | 32+8 | 16+8 | 8+8 | 8+16 |

## Table 3

Filippov system (1.1): enclosures of the switching points $(\theta^\pm,1)$, of the minimal period $\tau$ and of the Floquet multiplier $\mu$. For $\Gamma_0$ the landing point is $(\theta_0^+,1)$. [CSV](csv/table_03_filippov_orbits.csv)

| orbit | quantity | enclosure |
|---|---|---|
| Γ<sub>0</sub> | θ<sup>−</sup> | −37.4422734517462 ± 6.0·10<sup>−13</sup> |
|  | landing point | 0.5316372365231 ± 6.0·10<sup>−13</sup> |
|  | τ | 5.526252804520 ± 2.8·10<sup>−12</sup> |
| Γ<sub>1</sub> | θ<sup>+</sup> | 2.3397260505113 ± 1.3·10<sup>−13</sup> |
|  | θ<sup>−</sup> | −49.1904743701278 ± 1.3·10<sup>−13</sup> |
|  | τ | 5.1567275750365 ± 4.5·10<sup>−13</sup> |
|  | μ | 1.529889258566 ± 1.4·10<sup>−12</sup> |
| Γ<sub>2</sub> | θ<sup>+</sup> | 18.6600272799042 ± 4.8·10<sup>−13</sup> |
|  | θ<sup>−</sup> | −266.3994560791994 ± 4.6·10<sup>−13</sup> |
|  | τ | 5.755197540259 ± 2.1·10<sup>−12</sup> |
|  | μ | 0.826442715445 ± 2.9·10<sup>−12</sup> |
| Γ<sub>3</sub> | θ<sup>+</sup> | 134.7742821143993 ± 7.1·10<sup>−13</sup> |
|  | θ<sup>−</sup> | −1844.2680506942950 ± 7.0·10<sup>−13</sup> |
|  | τ | 5.944687866962 ± 3.0·10<sup>−12</sup> |
|  | μ | 1.250419369569 ± 6.2·10<sup>−12</sup> |

## Table 4

The four orbits of the Filippov system for $\beta\in[0.79,0.84]$, with one column for each orbit: truncation order $m$, number of parameter intervals, smallest and largest length $2h$ of an interval, enclosures of the ranges of $\theta^-$, of $\theta^+$ and of the multiplier for $\beta\in[0.79,0.84]$, rounded outwards, and computing time in seconds. [CSV](csv/table_04_filippov_branches.csv)

|   | Γ<sub>0</sub> | Γ<sub>1</sub> | Γ<sub>2</sub> | Γ<sub>3</sub> |
|---|---|---|---|---|
| truncation order m | 24 | 24 | 28 | 32 |
| intervals | 363 | 4549 | 9751 | 5680 |
| smallest length 2h | 2.0·10<sup>−6</sup> | 1.0·10<sup>−6</sup> | 1.2·10<sup>−7</sup> | 1.9·10<sup>−6</sup> |
| largest length 2h | 2.3·10<sup>−4</sup> | 3.7·10<sup>−5</sup> | 8.5·10<sup>−6</sup> | 1.2·10<sup>−5</sup> |
| range of θ<sup>−</sup> | [−38.89,−31.83] | [−73.90,−46.16] | [−318.60,−117.90] | [−2801.63,−1623.44] |
| range of θ<sup>+</sup> | [−0.59,0.82] | [1.90,5.17] | [8.87,21.86] | [114.68,233.75] |
| range of μ |  | [1.136,1.572] | [0.813,0.907] | [1.200,1.368] |
| time | 22 | 263 | 811 | 612 |

## Table 5

Chua's circuit (1.2) in the spiral regime: word, number $k$ of returns, minimal period $\tau$ and Floquet multipliers $\mu_1,\mu_2$ of the 28 orbits. [CSV](csv/table_05_chua_spiral_orbits.csv)

| word | k | τ | μ<sub>1</sub> | μ<sub>2</sub> |
|---|---|---|---|---|
| 1 | 1 | 6.624299771 | −1.743226147 | −5.67571·10<sup>−3</sup> |
| 01 | 2 | 13.09044201 | −2.208149971 | −2.74771·10<sup>−5</sup> |
| 0111 | 4 | 26.23944853 | −4.672021717 | −8.99472·10<sup>−10</sup> |
| 010111 | 6 | 39.37300430 | 10.05491693 | 2.83729·10<sup>−14</sup> |
| 011111 | 6 | 39.43974017 | −9.757841186 | −3.48487·10<sup>−14</sup> |
| 01010111 | 8 | 52.44177443 | −22.45808664 | −7.26464·10<sup>−19</sup> |
| 01011111 | 8 | 52.61538483 | 21.50194379 | 1.22598·10<sup>−18</sup> |
| 01111111 | 8 | 52.66725227 | −21.77118922 | −1.40181·10<sup>−18</sup> |
| 010111111 | 9 | 59.24419531 | −15.38303102 | −1.66263·10<sup>−20</sup> |
| 011111111 | 9 | 59.26817126 | 18.05520777 | 1.52228·10<sup>−20</sup> |
| 0101010111 | 10 | 65.54157205 | 49.31808935 | 2.05738·10<sup>−23</sup> |
| 0101011111 | 10 | 65.66738382 | −46.93927507 | −3.02620·10<sup>−23</sup> |
| 0101110111 | 10 | 65.59878775 | −47.37170054 | −2.44489·10<sup>−23</sup> |
| 0101111111 | 10 | 65.86419015 | 52.5114686 | 4.84872·10<sup>−23</sup> |
| 0111011111 | 10 | 65.68734449 | 45.80516951 | 3.20990·10<sup>−23</sup> |
| 0111111111 | 10 | 65.90737454 | −54.84189220 | −5.26127·10<sup>−23</sup> |
| 01011111111 | 11 | 72.49005531 | −69.3236850 | −3.61113·10<sup>−25</sup> |
| 01111111111 | 11 | 72.52395601 | 75.63961684 | 3.65843·10<sup>−25</sup> |
| 010101010111 | 12 | 78.62768294 | −109.1716707 | −5.57418·10<sup>−28</sup> |
| 010101011111 | 12 | 78.77549220 | 103.7506216 | 8.75253·10<sup>−28</sup> |
| 010101110111 | 12 | 78.67725105 | 105.2277923 | 6.45596·10<sup>−28</sup> |
| 010101111111 | 12 | 78.90933783 | −108.5017554 | −1.22931·10<sup>−27</sup> |
| 010111011111 | 12 | 78.81511864 | −101.4158935 | −9.83128·10<sup>−28</sup> |
| 010111110111 | 12 | 78.82584205 | −97.6018632 | −1.02947·10<sup>−27</sup> |
| 010111111111 | 12 | 79.11325927 | 144.3327982 | 1.72125·10<sup>−27</sup> |
| 011101111111 | 12 | 78.92329540 | 105.3945923 | 1.29257·10<sup>−27</sup> |
| 011111111111 | 12 | 79.15285689 | −153.0477018 | −1.82230·10<sup>−27</sup> |
| 0101111111011111 | 16 | 105.2873858 | −468.7409921 | −1.73968·10<sup>−36</sup> |

## Table 6

Chua's circuit (1.3) in the double scroll regime: itinerary, minimal period $\tau$ and Floquet multipliers $\mu_1,\mu_2$. The two orbits marked with an asterisk are invariant under $u\mapsto-u$. The data of the proofs are in Table 14. [CSV](csv/table_06_chua_double_scroll_orbits.csv)

| orbit | itinerary | τ | μ<sub>1</sub> | μ<sub>2</sub> |
|---|---|---|---|---|
| D<sub>0</sub>* | ab | 2.483054804 | 2.325109777 | 5.51950·10<sup>−4</sup> |
| D<sub>1</sub> | a | 2.425509167 | −3.219291097 | −4.11996·10<sup>−3</sup> |
| D<sub>2</sub> | a<sup>2</sup> | 7.002921264 | −18.40011480 | −2.02073·10<sup>−9</sup> |
| D<sub>3</sub> | a<sup>3</sup> | 7.120968760 | 27.92968424 | 1.19868·10<sup>−8</sup> |
| D<sub>4</sub> | a<sup>3</sup> | 9.399834405 | 47.51623256 | 3.64458·10<sup>−12</sup> |
| D<sub>5</sub>* | a<sup>2</sup>b<sup>2</sup> | 10.76083164 | 6.4745019 | 3.79783·10<sup>−10</sup> |
| D<sub>6</sub> | a<sup>2</sup>b<sup>2</sup> | 10.84371466 | −8.954044 | −3.03987·10<sup>−10</sup> |
| D<sub>7</sub> | (a<sup>2</sup>b<sup>2</sup>)<sup>2</sup> | 21.62462726 | −63.52121 | −1.08001·10<sup>−19</sup> |
| D<sub>8</sub> | a<sup>6</sup>b<sup>2</sup> | 24.80333853 | −1502.95505 | −1.25041·10<sup>−27</sup> |
| D<sub>9</sub> | a<sup>4</sup>b<sup>4</sup> | 26.35645812 | 194.95776 | 1.56710·10<sup>−30</sup> |
| D<sub>10</sub> | a<sup>3</sup>b<sup>6</sup> | 29.07043899 | −10256.7479 | −1.03744·10<sup>−34</sup> |
| D<sub>11</sub> | a<sup>3</sup>b<sup>3</sup>a<sup>2</sup>b<sup>2</sup> | 27.08219472 | −12906.21392 | −6.29483·10<sup>−27</sup> |
| D<sub>12</sub> | a<sup>4</sup>b<sup>7</sup> | 26.85844163 | −54285.992 | −1.53332·10<sup>−29</sup> |
| D<sub>13</sub> | a<sup>3</sup>b<sup>4</sup>a<sup>2</sup>b<sup>2</sup> | 33.53189107 | 31457.409 | 7.35690·10<sup>−36</sup> |
| D<sub>14</sub> | a<sup>3</sup>b<sup>5</sup>a<sup>2</sup>b<sup>2</sup> | 34.76673435 | −257202.171 | −1.04783·10<sup>−35</sup> |
| D<sub>15</sub> | (a<sup>2</sup>b<sup>2</sup>)<sup>3</sup> | 37.13377896 | 23812.1882 | 2.42142·10<sup>−37</sup> |
| D<sub>16</sub> | (a<sup>2</sup>b<sup>2</sup>)<sup>3</sup> | 38.80740809 | −29703.0013 | −4.63558·10<sup>−41</sup> |

## Table 7

The Lorenz system with a relay (1.4): word, number $M$ of segments, minimal period $\tau$ and Floquet multipliers $\mu_1,\mu_2$ of the twelve orbits, and data of the proofs: number $P$ of pieces, number $N$ of unknowns, $Z_1$ and $r_{\min}$; $m=32$ in all cases. The orbits marked with an asterisk are invariant under $(x,y,z)\mapsto(-x,-y,z)$. [CSV](csv/table_07_lorenz_relay_orbits.csv)

| word | M | τ | μ<sub>1</sub> | μ<sub>2</sub> | P | N | Z<sub>1</sub> | r<sub>min</sub> |
|---|---|---|---|---|---|---|---|---|
| LR* | 2 | 1.550265325 | 5.5149934 | 1.14045·10<sup>−10</sup> | 16 | 1542 | 0.084 | 2.6·10<sup>−15</sup> |
| LLR | 2 | 2.291237900 | 10.11366 | 2.48757·10<sup>−15</sup> | 21 | 2022 | 0.109 | 1.2·10<sup>−13</sup> |
| LLLR | 2 | 3.002719137 | 17.5124 | 8.5989·10<sup>−20</sup> | 28 | 2694 | 0.109 | 2.2·10<sup>−13</sup> |
| LLRR* | 2 | 3.061428461 | 18.6921 | 3.61134·10<sup>−20</sup> | 28 | 2694 | 0.109 | 1.4·10<sup>−13</sup> |
| LLLLR | 2 | 3.698086423 | 29.41 | 3.820·10<sup>−24</sup> | 34 | 3270 | 0.119 | 9.0·10<sup>−13</sup> |
| LLLRR | 2 | 3.790634138 | 32.1750 | 9.8562·10<sup>−25</sup> | 36 | 3462 | 0.105 | 5.8·10<sup>−14</sup> |
| LLRLR | 4 | 3.845969789 | 56.068 | 2.6551·10<sup>−25</sup> | 36 | 3468 | 0.109 | 1.2·10<sup>−13</sup> |
| LLLLLR | 2 | 4.382821520 | 49.206 | 1.9695·10<sup>−28</sup> | 41 | 3942 | 0.101 | 2.3·10<sup>−14</sup> |
| LLLLRR | 2 | 4.497611092 | 51.569 | 3.9145·10<sup>−29</sup> | 42 | 4038 | 0.107 | 1.5·10<sup>−13</sup> |
| LLLRLR | 4 | 4.563578844 | 98.271 | 8.3388·10<sup>−30</sup> | 43 | 4140 | 0.109 | 1.3·10<sup>−13</sup> |
| LLLRRR* | 2 | 4.530453527 | 57.169 | 2.25413·10<sup>−29</sup> | 42 | 4038 | 0.109 | 1.2·10<sup>−13</sup> |
| LLRLRR | 4 | 4.605826058 | 103.026 | 4.4651·10<sup>−30</sup> | 43 | 4140 | 0.110 | 1.4·10<sup>−13</sup> |

## Table 8

Relative radius of the enclosure of the multiplier $\mu$ of the Filippov orbits and of the unstable multiplier $\mu_1$ of the orbits of Chua's circuit: by Theorem 6.5 (columns G) and by Theorems 6.3 and 6.4 (columns E). For the three orbits marked with a dagger the column G was computed from a certificate with several pieces per segment. [CSV](csv/table_08_multiplier_radii.csv)

| orbit | G | E | orbit | G | E | orbit | G | E |
|---|---|---|---|---|---|---|---|---|
| Γ<sub>1</sub> | 9·10<sup>−9</sup> | 9·10<sup>−13</sup> | 0101111111 | 4·10<sup>−6</sup> | 3·10<sup>−10</sup> | D<sub>1</sub> | 5·10<sup>−11</sup> | 2·10<sup>−12</sup> |
| Γ<sub>2</sub> | 6·10<sup>−8</sup> | 4·10<sup>−12</sup> | 0111011111 | 4·10<sup>−8</sup> | 4·10<sup>−11</sup> | D<sub>2</sub> | 2·10<sup>−7</sup> | 2·10<sup>−11</sup> |
| Γ<sub>3</sub> | 6·10<sup>−8</sup> | 5·10<sup>−12</sup> | 0111111111 | 2·10<sup>−7</sup> | 5·10<sup>−11</sup> | D<sub>3</sub> | 3·10<sup>−6</sup> | 8·10<sup>−11</sup> |
| 1 | 3·10<sup>−11</sup> | 6·10<sup>−13</sup> | 01011111111 | 2·10<sup>−5</sup> | 5·10<sup>−10</sup> | D<sub>4</sub> | 2·10<sup>−5</sup> | 2·10<sup>−11</sup> |
| 01 | 5·10<sup>−10</sup> | 6·10<sup>−12</sup> | 01111111111 | 4·10<sup>−7</sup> | 6·10<sup>−11</sup> | D<sub>5</sub> | 7·10<sup>−7</sup> | 6·10<sup>−9</sup> |
| 0111 | 3·10<sup>−9</sup> | 2·10<sup>−11</sup> | 010101010111 | 5·10<sup>−8</sup> | 5·10<sup>−11</sup> | D<sub>6</sub> | 2·10<sup>−5</sup> | 3·10<sup>−8</sup> |
| 010111 | 2·10<sup>−8</sup> | 5·10<sup>−11</sup> | 010101011111 | 6·10<sup>−8</sup> | 8·10<sup>−11</sup> | D<sub>7</sub> | 5·10<sup>−5</sup> | 6·10<sup>−8</sup> |
| 011111 | 2·10<sup>−8</sup> | 3·10<sup>−11</sup> | 010101110111 | 6·10<sup>−8</sup> | 5·10<sup>−11</sup> | D<sub>8</sub> | 2·10<sup>−3</sup> | 7·10<sup>−10</sup> |
| 01010111 | 2·10<sup>−8</sup> | 3·10<sup>−11</sup> | 010101111111 | 2·10<sup>−7</sup> | 7·10<sup>−11</sup> | D<sub>9</sub> | 2·10<sup>−3</sup> | 1·10<sup>−8</sup> |
| 01011111 | 4·10<sup>−7</sup> | 2·10<sup>−10</sup> | 010111011111 | 6·10<sup>−8</sup> | 2·10<sup>−10</sup> | D<sub>10</sub>† | 3·10<sup>−3</sup> | 1·10<sup>−9</sup> |
| 01111111 | 6·10<sup>−8</sup> | 4·10<sup>−11</sup> | 010111110111 | 5·10<sup>−7</sup> | 2·10<sup>−10</sup> | D<sub>11</sub> | 6·10<sup>−3</sup> | 4·10<sup>−10</sup> |
| 010111111 | 2·10<sup>−5</sup> | 6·10<sup>−10</sup> | 010111111111 | 2·10<sup>−5</sup> | 4·10<sup>−10</sup> | D<sub>12</sub> | 4·10<sup>−2</sup> | 2·10<sup>−8</sup> |
| 011111111 | 2·10<sup>−7</sup> | 7·10<sup>−11</sup> | 011101111111 | 2·10<sup>−7</sup> | 6·10<sup>−11</sup> | D<sub>13</sub>† | 9·10<sup>−3</sup> | 2·10<sup>−8</sup> |
| 0101010111 | 3·10<sup>−8</sup> | 5·10<sup>−11</sup> | 011111111111 | 7·10<sup>−7</sup> | 6·10<sup>−11</sup> | D<sub>14</sub>† | 1·10<sup>−2</sup> | 3·10<sup>−9</sup> |
| 0101011111 | 4·10<sup>−8</sup> | 5·10<sup>−11</sup> | 0101111111011111 | 2·10<sup>−6</sup> | 6·10<sup>−11</sup> | D<sub>15</sub> | 2·10<sup>−2</sup> | 2·10<sup>−9</sup> |
| 0101110111 | 2·10<sup>−8</sup> | 7·10<sup>−11</sup> | D<sub>0</sub> | 2·10<sup>−11</sup> | 4·10<sup>−13</sup> | D<sub>16</sub> | 3·10<sup>−2</sup> | 8·10<sup>−10</sup> |

## Table 9

Sizes of the proofs in four settings: truncation order $m$, number of pieces $P$ and number of unknowns $N$; $M$ is the number of segments. The dash for the last spiral orbit means that the setting was not run: it would need about 15000 unknowns and more memory than our machine has. [CSV](csv/table_09_comparison_sizes.csv)

<table>
<tr><th rowspan="2">orbit</th><th rowspan="2">M</th><th colspan="3">pieces, scaled</th><th colspan="2">one series, scaled</th><th colspan="2">one series, unscaled</th><th colspan="3">pieces, unscaled</th></tr>
<tr><th>m</th><th>P</th><th>N</th><th>m</th><th>N</th><th>m</th><th>N</th><th>m</th><th>P</th><th>N</th></tr>
<tr><td>Γ<sub>1</sub></td><td>2</td><td>24</td><td>3</td><td>148</td><td>24</td><td>100</td><td>24</td><td>100</td><td>32</td><td>3</td><td>196</td></tr>
<tr><td>Γ<sub>2</sub></td><td>2</td><td>24</td><td>5</td><td>244</td><td>32</td><td>132</td><td>32</td><td>132</td><td>32</td><td>4</td><td>260</td></tr>
<tr><td>Γ<sub>3</sub></td><td>2</td><td>24</td><td>6</td><td>292</td><td>64</td><td>260</td><td>64</td><td>260</td><td>28</td><td>5</td><td>284</td></tr>
<tr><td>1</td><td>2</td><td>32</td><td>2</td><td>198</td><td>24</td><td>150</td><td>48</td><td>294</td><td>16</td><td>20</td><td>966</td></tr>
<tr><td>01</td><td>4</td><td>32</td><td>4</td><td>396</td><td>24</td><td>300</td><td>48</td><td>588</td><td>16</td><td>38</td><td>1836</td></tr>
<tr><td>0111</td><td>8</td><td>32</td><td>8</td><td>792</td><td>24</td><td>600</td><td>48</td><td>1176</td><td>16</td><td>77</td><td>3720</td></tr>
<tr><td>01010111</td><td>16</td><td>32</td><td>16</td><td>1584</td><td>24</td><td>1200</td><td>48</td><td>2352</td><td>16</td><td>155</td><td>7488</td></tr>
<tr><td>0101111111011111</td><td>32</td><td>32</td><td>34</td><td>3360</td><td>24</td><td>2400</td><td>48</td><td>4704</td><td>–</td><td>–</td><td>–</td></tr>
<tr><td>D<sub>1</sub></td><td>2</td><td>32</td><td>2</td><td>198</td><td>24</td><td>150</td><td>24</td><td>150</td><td>20</td><td>6</td><td>366</td></tr>
<tr><td>D<sub>3</sub></td><td>6</td><td>32</td><td>7</td><td>690</td><td>24</td><td>450</td><td>24</td><td>450</td><td>20</td><td>19</td><td>1158</td></tr>
<tr><td>D<sub>7</sub></td><td>16</td><td>24</td><td>28</td><td>2064</td><td>24</td><td>1200</td><td>32</td><td>1584</td><td>28</td><td>41</td><td>3492</td></tr>
<tr><td>D<sub>16</sub></td><td>24</td><td>32</td><td>35</td><td>3432</td><td>48</td><td>3528</td><td>48</td><td>3528</td><td>20</td><td>99</td><td>6012</td></tr>
</table>

## Table 10

The proofs of Table 9: bound $Z_1$, radius $r_{\min}$ and wall clock time $t$ in seconds, Newton's method included. [CSV](csv/table_10_comparison_times.csv)

<table>
<tr><th rowspan="2">orbit</th><th colspan="3">pieces, scaled</th><th colspan="3">one series, scaled</th></tr>
<tr><th>Z<sub>1</sub></th><th>r<sub>min</sub></th><th>t</th><th>Z<sub>1</sub></th><th>r<sub>min</sub></th><th>t</th></tr>
<tr><td>Γ<sub>1</sub></td><td>0.23</td><td>9·10<sup>−15</sup></td><td>0.1</td><td>0.47</td><td>2·10<sup>−13</sup></td><td>0.1</td></tr>
<tr><td>Γ<sub>2</sub></td><td>0.21</td><td>5·10<sup>−14</sup></td><td>0.3</td><td>0.32</td><td>5·10<sup>−13</sup></td><td>0.2</td></tr>
<tr><td>Γ<sub>3</sub></td><td>0.21</td><td>4·10<sup>−13</sup></td><td>0.4</td><td>0.15</td><td>7·10<sup>−13</sup></td><td>0.3</td></tr>
<tr><td>1</td><td>0.22</td><td>5·10<sup>−16</sup></td><td>0.2</td><td>0.29</td><td>1·10<sup>−15</sup></td><td>0.1</td></tr>
<tr><td>01</td><td>0.23</td><td>7·10<sup>−16</sup></td><td>0.3</td><td>0.31</td><td>2·10<sup>−15</sup></td><td>0.2</td></tr>
<tr><td>0111</td><td>0.24</td><td>7·10<sup>−16</sup></td><td>1.3</td><td>0.32</td><td>3·10<sup>−15</sup></td><td>0.7</td></tr>
<tr><td>01010111</td><td>0.24</td><td>7·10<sup>−16</sup></td><td>6.4</td><td>0.32</td><td>3·10<sup>−15</sup></td><td>2.8</td></tr>
<tr><td>0101111111011111</td><td>0.23</td><td>6·10<sup>−16</sup></td><td>22</td><td>0.33</td><td>4·10<sup>−15</sup></td><td>9.8</td></tr>
<tr><td>D<sub>1</sub></td><td>0.19</td><td>5·10<sup>−16</sup></td><td>0.1</td><td>0.25</td><td>2·10<sup>−15</sup></td><td>0.1</td></tr>
<tr><td>D<sub>3</sub></td><td>0.21</td><td>5·10<sup>−16</sup></td><td>0.9</td><td>0.32</td><td>2·10<sup>−14</sup></td><td>0.4</td></tr>
<tr><td>D<sub>7</sub></td><td>0.19</td><td>6·10<sup>−16</sup></td><td>8.8</td><td>0.38</td><td>3·10<sup>−13</sup></td><td>5.9</td></tr>
<tr><td>D<sub>16</sub></td><td>0.22</td><td>9·10<sup>−16</sup></td><td>27</td><td>0.38</td><td>8·10<sup>−15</sup></td><td>28</td></tr>
</table>

<table>
<tr><th rowspan="2">orbit</th><th colspan="3">one series, unscaled</th><th colspan="3">pieces, unscaled</th></tr>
<tr><th>Z<sub>1</sub></th><th>r<sub>min</sub></th><th>t</th><th>Z<sub>1</sub></th><th>r<sub>min</sub></th><th>t</th></tr>
<tr><td>Γ<sub>1</sub></td><td>0.55</td><td>5·10<sup>−14</sup></td><td>0.1</td><td>0.21</td><td>8·10<sup>−15</sup></td><td>0.1</td></tr>
<tr><td>Γ<sub>2</sub></td><td>0.67</td><td>9·10<sup>−13</sup></td><td>0.2</td><td>0.22</td><td>5·10<sup>−14</sup></td><td>0.3</td></tr>
<tr><td>Γ<sub>3</sub></td><td>0.38</td><td>3·10<sup>−13</sup></td><td>0.3</td><td>0.21</td><td>2·10<sup>−13</sup></td><td>0.2</td></tr>
<tr><td>1</td><td>0.86</td><td>8·10<sup>−15</sup></td><td>0.3</td><td>0.24</td><td>1·10<sup>−15</sup></td><td>1.6</td></tr>
<tr><td>01</td><td>0.93</td><td>3·10<sup>−14</sup></td><td>0.7</td><td>0.26</td><td>7·10<sup>−16</sup></td><td>5.5</td></tr>
<tr><td>0111</td><td>0.96</td><td>6·10<sup>−14</sup></td><td>3.9</td><td>0.28</td><td>2·10<sup>−15</sup></td><td>29</td></tr>
<tr><td>01010111</td><td>0.96</td><td>5·10<sup>−14</sup></td><td>12</td><td>0.30</td><td>2·10<sup>−15</sup></td><td>146</td></tr>
<tr><td>0101111111011111</td><td>0.98</td><td>2·10<sup>−13</sup></td><td>51</td><td>–</td><td>–</td><td>–</td></tr>
<tr><td>D<sub>1</sub></td><td>0.59</td><td>3·10<sup>−15</sup></td><td>0.1</td><td>0.23</td><td>4·10<sup>−16</sup></td><td>0.4</td></tr>
<tr><td>D<sub>3</sub></td><td>0.74</td><td>6·10<sup>−14</sup></td><td>0.4</td><td>0.23</td><td>4·10<sup>−16</sup></td><td>2.2</td></tr>
<tr><td>D<sub>7</sub></td><td>0.67</td><td>2·10<sup>−15</sup></td><td>11</td><td>0.24</td><td>4·10<sup>−16</sup></td><td>36</td></tr>
<tr><td>D<sub>16</sub></td><td>0.89</td><td>4·10<sup>−14</sup></td><td>28</td><td>0.24</td><td>5·10<sup>−16</sup></td><td>110</td></tr>
</table>

## Table 11

The second proof for the orbits of Chua's circuit: number of orbits, numbers of orbits proved with 128, 192 and 256 bits, largest radius $r$, largest number of boxes on an arc, and total computing times in seconds of the second proof and of the proof with Chebyshev series. [CSV](csv/table_11_second_proof.csv)

|   | spiral regime | double scroll regime |
|---|---|---|
| orbits | 28 | 17 |
| proved with 128 bits | 17 | 12 |
| proved with 192 bits | 11 | 5 |
| proved with 256 bits | 0 | 0 |
| largest radius r | 5.5·10<sup>−19</sup> | 1.9·10<sup>−19</sup> |
| largest number of boxes | 32 | 128 |
| time of the second proof | 1.8 | 0.8 |
| time with Chebyshev series | 104 | 176 |

## Table 12

Averages over the periodic orbits in the spiral regime: number of orbits with $k$ returns, number of points of $\mathrm{Fix}_k$, the sum $\Xi_k$, the weighted average $\lambda^{(k)}$, and the average of $k^{-1}\,\log\lvert \Lambda\rvert$ with equal weights divided by the mean return time. [CSV](csv/table_12_spiral_averages.csv)

| k | orbits | points | Ξ<sub>k</sub> | λ<sup>(k)</sup> | equal weights |
|---|---|---|---|---|---|
| 1 | 1 | 1 | 0.574 | 0.0839 | 0.0846 |
| 2 | 1 | 3 | 1.235 | 0.0668 | 0.0684 |
| 3 | 0 | 1 | 0.189 | 0.0839 | 0.0846 |
| 4 | 1 | 7 | 1.375 | 0.0613 | 0.0628 |
| 5 | 0 | 1 | 0.062 | 0.0839 | 0.0846 |
| 6 | 2 | 15 | 1.433 | 0.0591 | 0.0602 |
| 7 | 0 | 1 | 0.020 | 0.0839 | 0.0846 |
| 8 | 3 | 31 | 1.375 | 0.0590 | 0.0596 |
| 9 | 2 | 19 | 1.090 | 0.0476 | 0.0495 |
| 10 | 6 | 63 | 1.260 | 0.0594 | 0.0598 |
| 11 | 2 | 23 | 0.306 | 0.0592 | 0.0603 |
| 12 | 9 | 127 | 1.147 | 0.0595 | 0.0599 |

## Table 13

Chua's circuit (1.2) in the spiral regime: data of the proofs, in the notation of Table 2, with the largest number $L$ of boxes on a segment. [CSV](csv/table_13_chua_spiral_proofs.csv)

| word | m | N | Y | Z<sub>0</sub> | Z<sub>1</sub> | Z<sub>2</sub> | r<sub>min</sub> | r<sub>max</sub> | L |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 24 | 150 | 6.8·10<sup>−16</sup> | 6.9·10<sup>−14</sup> | 0.289 | 1.7·10<sup>2</sup> | 9.7·10<sup>−16</sup> | 4.3·10<sup>−3</sup> | 8 |
| 01 | 24 | 300 | 1.3·10<sup>−15</sup> | 2.6·10<sup>−13</sup> | 0.313 | 8.3·10<sup>2</sup> | 1.9·10<sup>−15</sup> | 8.2·10<sup>−4</sup> | 8 |
| 0111 | 24 | 600 | 1.8·10<sup>−15</sup> | 9.4·10<sup>−13</sup> | 0.324 | 1.4·10<sup>3</sup> | 2.7·10<sup>−15</sup> | 4.9·10<sup>−4</sup> | 8 |
| 010111 | 24 | 900 | 1.8·10<sup>−15</sup> | 1.5·10<sup>−12</sup> | 0.327 | 2.7·10<sup>3</sup> | 2.7·10<sup>−15</sup> | 2.5·10<sup>−4</sup> | 8 |
| 011111 | 24 | 900 | 2.2·10<sup>−15</sup> | 1.2·10<sup>−12</sup> | 0.330 | 2.1·10<sup>3</sup> | 3.2·10<sup>−15</sup> | 3.2·10<sup>−4</sup> | 8 |
| 01010111 | 24 | 1200 | 1.9·10<sup>−15</sup> | 1.7·10<sup>−12</sup> | 0.325 | 2.3·10<sup>3</sup> | 2.8·10<sup>−15</sup> | 2.9·10<sup>−4</sup> | 8 |
| 01011111 | 24 | 1200 | 2.1·10<sup>−15</sup> | 2.3·10<sup>−12</sup> | 0.332 | 3.7·10<sup>3</sup> | 3.2·10<sup>−15</sup> | 1.8·10<sup>−4</sup> | 8 |
| 01111111 | 24 | 1200 | 2.5·10<sup>−15</sup> | 2.5·10<sup>−12</sup> | 0.332 | 3.1·10<sup>3</sup> | 3.7·10<sup>−15</sup> | 2.1·10<sup>−4</sup> | 8 |
| 010111111 | 24 | 1350 | 2.6·10<sup>−15</sup> | 3.5·10<sup>−12</sup> | 0.335 | 8.0·10<sup>3</sup> | 3.9·10<sup>−15</sup> | 8.3·10<sup>−5</sup> | 16 |
| 011111111 | 24 | 1350 | 2.7·10<sup>−15</sup> | 5.7·10<sup>−12</sup> | 0.335 | 7.5·10<sup>3</sup> | 4.0·10<sup>−15</sup> | 8.8·10<sup>−5</sup> | 16 |
| 0101010111 | 24 | 1500 | 2.0·10<sup>−15</sup> | 1.6·10<sup>−12</sup> | 0.326 | 2.5·10<sup>3</sup> | 2.9·10<sup>−15</sup> | 2.6·10<sup>−4</sup> | 8 |
| 0101011111 | 24 | 1500 | 2.1·10<sup>−15</sup> | 2.6·10<sup>−12</sup> | 0.331 | 3.2·10<sup>3</sup> | 3.1·10<sup>−15</sup> | 2.1·10<sup>−4</sup> | 8 |
| 0101110111 | 24 | 1500 | 1.9·10<sup>−15</sup> | 1.8·10<sup>−12</sup> | 0.327 | 2.3·10<sup>3</sup> | 2.8·10<sup>−15</sup> | 2.9·10<sup>−4</sup> | 8 |
| 0101111111 | 24 | 1500 | 2.7·10<sup>−15</sup> | 2.0·10<sup>−12</sup> | 0.333 | 4.4·10<sup>3</sup> | 4.1·10<sup>−15</sup> | 1.5·10<sup>−4</sup> | 8 |
| 0111011111 | 24 | 1500 | 2.1·10<sup>−15</sup> | 1.7·10<sup>−12</sup> | 0.330 | 2.7·10<sup>3</sup> | 3.2·10<sup>−15</sup> | 2.4·10<sup>−4</sup> | 8 |
| 0111111111 | 24 | 1500 | 2.6·10<sup>−15</sup> | 2.8·10<sup>−12</sup> | 0.333 | 3.9·10<sup>3</sup> | 3.9·10<sup>−15</sup> | 1.6·10<sup>−4</sup> | 8 |
| 01011111111 | 24 | 1650 | 2.7·10<sup>−15</sup> | 2.1·10<sup>−12</sup> | 0.334 | 5.7·10<sup>3</sup> | 4.0·10<sup>−15</sup> | 1.1·10<sup>−4</sup> | 16 |
| 01111111111 | 24 | 1650 | 2.4·10<sup>−15</sup> | 4.0·10<sup>−12</sup> | 0.334 | 5.2·10<sup>3</sup> | 3.6·10<sup>−15</sup> | 1.2·10<sup>−4</sup> | 16 |
| 010101010111 | 24 | 1800 | 1.8·10<sup>−15</sup> | 2.0·10<sup>−12</sup> | 0.326 | 2.5·10<sup>3</sup> | 2.6·10<sup>−15</sup> | 2.7·10<sup>−4</sup> | 8 |
| 010101011111 | 24 | 1800 | 2.1·10<sup>−15</sup> | 2.6·10<sup>−12</sup> | 0.331 | 3.4·10<sup>3</sup> | 3.1·10<sup>−15</sup> | 1.9·10<sup>−4</sup> | 8 |
| 010101110111 | 24 | 1800 | 2.0·10<sup>−15</sup> | 2.1·10<sup>−12</sup> | 0.325 | 2.4·10<sup>3</sup> | 2.9·10<sup>−15</sup> | 2.8·10<sup>−4</sup> | 8 |
| 010101111111 | 24 | 1800 | 2.4·10<sup>−15</sup> | 1.7·10<sup>−12</sup> | 0.333 | 4.1·10<sup>3</sup> | 3.6·10<sup>−15</sup> | 1.6·10<sup>−4</sup> | 8 |
| 010111011111 | 24 | 1800 | 2.3·10<sup>−15</sup> | 2.1·10<sup>−12</sup> | 0.331 | 2.9·10<sup>3</sup> | 3.5·10<sup>−15</sup> | 2.3·10<sup>−4</sup> | 8 |
| 010111110111 | 24 | 1800 | 2.2·10<sup>−15</sup> | 2.0·10<sup>−12</sup> | 0.330 | 3.1·10<sup>3</sup> | 3.3·10<sup>−15</sup> | 2.1·10<sup>−4</sup> | 8 |
| 010111111111 | 24 | 1800 | 2.6·10<sup>−15</sup> | 2.5·10<sup>−12</sup> | 0.334 | 4.9·10<sup>3</sup> | 3.9·10<sup>−15</sup> | 1.3·10<sup>−4</sup> | 8 |
| 011101111111 | 24 | 1800 | 2.3·10<sup>−15</sup> | 2.2·10<sup>−12</sup> | 0.333 | 3.6·10<sup>3</sup> | 3.4·10<sup>−15</sup> | 1.8·10<sup>−4</sup> | 8 |
| 011111111111 | 24 | 1800 | 2.7·10<sup>−15</sup> | 2.9·10<sup>−12</sup> | 0.334 | 4.4·10<sup>3</sup> | 4.0·10<sup>−15</sup> | 1.5·10<sup>−4</sup> | 8 |
| 0101111111011111 | 24 | 2400 | 2.5·10<sup>−15</sup> | 2.6·10<sup>−12</sup> | 0.332 | 4.0·10<sup>3</sup> | 3.7·10<sup>−15</sup> | 1.6·10<sup>−4</sup> | 8 |

## Table 14

Chua's circuit (1.3) in the double scroll regime: data of the proofs, in the notation of Table 2, with the largest number $L$ of boxes on a segment. [CSV](csv/table_14_chua_double_scroll_proofs.csv)

| orbit | m | N | Y | Z<sub>0</sub> | Z<sub>1</sub> | Z<sub>2</sub> | r<sub>min</sub> | r<sub>max</sub> | L |
|---|---|---|---|---|---|---|---|---|---|
| D<sub>0</sub> | 24 | 300 | 5.3·10<sup>−16</sup> | 2.3·10<sup>−13</sup> | 0.187 | 1.2·10<sup>3</sup> | 6.6·10<sup>−16</sup> | 7.1·10<sup>−4</sup> | 8 |
| D<sub>1</sub> | 24 | 150 | 9.9·10<sup>−16</sup> | 6.5·10<sup>−14</sup> | 0.255 | 3.9·10<sup>2</sup> | 1.4·10<sup>−15</sup> | 1.9·10<sup>−3</sup> | 8 |
| D<sub>2</sub> | 48 | 588 | 2.6·10<sup>−15</sup> | 1.1·10<sup>−12</sup> | 0.338 | 5.5·10<sup>3</sup> | 4.0·10<sup>−15</sup> | 1.1·10<sup>−4</sup> | 32 |
| D<sub>3</sub> | 24 | 450 | 1.3·10<sup>−14</sup> | 1.1·10<sup>−12</sup> | 0.323 | 3.6·10<sup>3</sup> | 2.0·10<sup>−14</sup> | 1.9·10<sup>−4</sup> | 16 |
| D<sub>4</sub> | 48 | 882 | 2.3·10<sup>−15</sup> | 2.6·10<sup>−12</sup> | 0.349 | 1.6·10<sup>4</sup> | 3.5·10<sup>−15</sup> | 4.2·10<sup>−5</sup> | 64 |
| D<sub>5</sub> | 24 | 600 | 1.6·10<sup>−14</sup> | 8.2·10<sup>−12</sup> | 0.347 | 1.9·10<sup>4</sup> | 2.4·10<sup>−14</sup> | 3.4·10<sup>−5</sup> | 8 |
| D<sub>6</sub> | 24 | 600 | 1.0·10<sup>−13</sup> | 8.0·10<sup>−12</sup> | 0.377 | 2.1·10<sup>4</sup> | 1.7·10<sup>−13</sup> | 2.9·10<sup>−5</sup> | 8 |
| D<sub>7</sub> | 24 | 1200 | 1.3·10<sup>−13</sup> | 2.1·10<sup>−11</sup> | 0.380 | 2.4·10<sup>4</sup> | 2.1·10<sup>−13</sup> | 2.6·10<sup>−5</sup> | 8 |
| D<sub>8</sub> | 48 | 2352 | 3.3·10<sup>−15</sup> | 1.1·10<sup>−10</sup> | 0.395 | 2.6·10<sup>5</sup> | 5.5·10<sup>−15</sup> | 2.3·10<sup>−6</sup> | 64 |
| D<sub>9</sub> | 48 | 2352 | 2.2·10<sup>−14</sup> | 2.4·10<sup>−10</sup> | 0.545 | 1.3·10<sup>5</sup> | 4.7·10<sup>−14</sup> | 3.6·10<sup>−6</sup> | 128 |
| D<sub>10</sub> | 48 | 2646 | 3.2·10<sup>−14</sup> | 7.2·10<sup>−11</sup> | 0.556 | 1.6·10<sup>5</sup> | 7.1·10<sup>−14</sup> | 2.7·10<sup>−6</sup> | 64 |
| D<sub>11</sub> | 32 | 1980 | 7.6·10<sup>−16</sup> | 3.1·10<sup>−11</sup> | 0.351 | 9.3·10<sup>4</sup> | 1.2·10<sup>−15</sup> | 6.9·10<sup>−6</sup> | 32 |
| D<sub>12</sub> | 24 | 1650 | 3.1·10<sup>−13</sup> | 1.2·10<sup>−12</sup> | 0.355 | 3.6·10<sup>3</sup> | 4.8·10<sup>−13</sup> | 1.8·10<sup>−4</sup> | 16 |
| D<sub>13</sub> | 48 | 3234 | 2.2·10<sup>−14</sup> | 2.0·10<sup>−10</sup> | 0.548 | 1.3·10<sup>5</sup> | 4.9·10<sup>−14</sup> | 3.5·10<sup>−6</sup> | 128 |
| D<sub>14</sub> | 48 | 3528 | 4.2·10<sup>−15</sup> | 4.4·10<sup>−11</sup> | 0.356 | 9.0·10<sup>4</sup> | 6.5·10<sup>−15</sup> | 7.1·10<sup>−6</sup> | 32 |
| D<sub>15</sub> | 48 | 3528 | 5.1·10<sup>−15</sup> | 7.0·10<sup>−11</sup> | 0.385 | 6.8·10<sup>4</sup> | 8.3·10<sup>−15</sup> | 9.0·10<sup>−6</sup> | 128 |
| D<sub>16</sub> | 48 | 3528 | 4.5·10<sup>−15</sup> | 4.4·10<sup>−11</sup> | 0.385 | 6.4·10<sup>4</sup> | 7.3·10<sup>−15</sup> | 9.5·10<sup>−6</sup> | 128 |
