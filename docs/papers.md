# Библиография: звуковые сопла, дросселирование, истечение в вакуум

Ссылки сгруппированы по роли в расчёте. DOI/URL проверены на момент
сбора (2026-09-25). Обзор постановки — в [`obzor-sopel-cfd.md`](obzor-sopel-cfd.md).

## A. Эталонная геометрия и стандарты

| # | Работа | Зачем |
|---|--------|--------|
| A1 | ISO 9300:2022. *Measurement of gas flow by means of critical flow nozzles*. [iso.org](https://www.iso.org/standard/77401.html) | Два канонических контура (toroidal / cylindrical), \(C_d(\mathrm{Re})\), critical back-pressure ratio |
| A2 | MacDonald M. *An Introduction to Sonic Nozzles and ISO 9300*. MetHyInfra workshop, 2022. [PDF](https://www.methyinfra.ptb.de/fileadmin/documents/empir-2021/methyinfra/documents/MetHyInfra_Nozzle_WS_MacDonald_Introduction_to_Sonic_Nozzles_and_ISO_9300.pdf) | Картинки геометрии, CBPR, практика |
| A3 | MacDonald M. et al. *Good Practice Guide on the dimensional characterisation of sonic nozzles*. MetHyInfra D3, 2022. [PDF](https://www.methyinfra.ptb.de/fileadmin/documents/empir-2021/methyinfra/documents/D3_-_Good_Practice_Guide_on_dimensional_characterisation.pdf) | Как обмерять \(d_*\), \(r_c\), шероховатость |
| A4 | Kreuzová T. *Transonic flow field in critical flow Venturi nozzle*. Applied and Computational Mechanics, 2024. [doi:10.24132/acm.2024.880](https://doi.org/10.24132/acm.2024.880) | Явные формулы \(R^+(x^+)\) для обоих ISO-контуров + OpenFOAM |

## B. CFD звуковых / критических сопел (континуум)

| # | Работа | Зачем |
|---|--------|--------|
| B1 | Böckler H. et al. *Improved flow prediction of non-ideal sonic nozzles by CFD-based surrogate modelling*. Eng. Appl. Comput. Fluid Mech. 19, 2025. [doi:10.1080/19942060.2025.2499131](https://doi.org/10.1080/19942060.2025.2499131) | 121 геометрия, влияние \(r_c\) и длины перехода на \(C_d\) |
| B2 | Lambert M. et al. *Numerical investigation of boundary layer effects within cylindrical critical flow Venturi nozzles*. IMEKO TC9, 2022. [doi:10.21014/tc9-2022.092](https://doi.org/10.21014/tc9-2022.092) | Цилиндрическое ISO, \(d_*=1\) мм, клин 5°, переходный SST |
| B3 | Ünsal B., Koç İ. CFD toroidal CFVN, transition / roughness (см. цитирование в B2) | Шероховатость и переход в тороидальном горле |
| B4 | Carter M. et al. / Mickan B. — premature unchoking of CFVN at low Re. IMEKO TC9 2022. [doi:10.21014/tc9-2022.094](https://doi.org/10.21014/tc9-2022.094) | Когда вакуума «не хватает» и сопло отпирается |

## C. Свободная струя из звукового отверстия / сопла в вакуум

| # | Работа | Зачем |
|---|--------|--------|
| C1 | Ashkenas H., Sherman F.S. *Structure and utilization of supersonic free jets in low density wind tunnels*. Rarefied Gas Dynamics, 1966. [NTRS 19660017917](https://ntrs.nasa.gov/citations/19660017917) | Формулы \(M(x)\), \(x_m/D\), тонкая диафрагма \(t/D=0.0266\) |
| C2 | Owen P.L., Thornhill C.K. *The flow in an axially-symmetric supersonic jet from a nearly-sonic orifice into a vacuum*. ARC R&M 2616, 1948. [Cranfield](https://reports.aerade.cranfield.ac.uk/handle/1826.2/3154) | Метод характеристик, универсальное ближнее поле |
| C3 | Love E.S., Grigsby C.E., Lee L.P., Woodling M.J. *Experimental and theoretical studies of axisymmetric free jets*. NASA TR R-6, 1959. [NTRS](https://ntrs.nasa.gov/citations/19980228067) | Звуковые и сверхзвуковые сопла, граница струи, диск Маха |
| C4 | Adamson T.C., Nicholls J.A. *On the structure of jets from highly underexpanded nozzles into still air*. J. Aero/Space Sci., 1959. [doi:10.2514/8.7912](https://doi.org/10.2514/8.7912) | Положение диска Маха |
| C5 | Addy A.L. *Effects of axisymmetric sonic nozzle geometry on Mach disk characteristics*. AIAA J. 19(1), 1981. [doi:10.2514/3.7751](https://doi.org/10.2514/3.7751) | Влияние формы звукового сопла на диск Маха |
| C6 | Hatanaka K., Saito T. *Influence of nozzle geometry on underexpanded axisymmetric free jet characteristics*. Shock Waves 22, 2012. [doi:10.1007/s00193-012-0391-x](https://doi.org/10.1007/s00193-012-0391-x) | Геометрия сопла → структура недорасширенной струи |

## D. Прямые аналоги вашей постановки (звуковое сопло + вакуумная камера + CFD)

| # | Работа | Зачем |
|---|--------|--------|
| D1 | Dubrovin K.A., Yarkov L.V., Zarvin A.E., Zaitsev A.V., Kalyada V.V., Yaskin A.S., Bondar Ye.A. *Numerical and experimental simulation of supersonic gas outflow into a low-density medium*. Aerospace 11(11), 905, 2024. [doi:10.3390/aerospace11110905](https://doi.org/10.3390/aerospace11110905) | **Главный аналог.** Звуковое сопло, N₂, LEMPUS-2, Fluent NS + SMILE DSMC, \(d_*=0.51\) и \(1.12\) мм |
| D2 | Yarkov L.V. et al. *Jet expansion into the vacuum chamber: kinetic-continuum computations and validation against experiments*. Phys. Fluids, 2024. [doi:10.1063/5.0187510](https://doi.org/10.1063/5.0187510) | Те же сопла 0.5 / 1.2 мм, \(p_0=20\)–\(30\) кПа, \(p_\infty=0.16\)–\(1\) Па |
| D3 | Ярков Л.В. и др. *Экспериментальное и численное моделирование истечения сверхзвуковых струй в разреженную среду. Часть 1: течения без влияния конденсации*. Изв. РАН. Механика жидкости и газа, 2024. [doi:10.1134/S0015462824604340](https://doi.org/10.1134/S0015462824604340) | Русскоязычная версия, электронно-пучковая диагностика |
| D4 | Zarvin A.E. et al. *LEMPUS-2: Laboratory vacuum facility for comprehensive study of rarefied flows*. Vacuum, 2026. [doi:10.1016/j.vacuum.2026.115564](https://doi.org/10.1016/j.vacuum.2026.115564) | Описание стенда, откуда брать граничные условия |
| D5 | Dubrovin K.A. et al. *On the formation of an external cluster flow in a supersonic jet*. E3S Web Conf. 459, 01002, 2023. [doi:10.1051/e3sconf/202345901002](https://doi.org/10.1051/e3sconf/202345901002) | Коническое сопло LEMPUS: \(d_*=0.24\) мм, \(\alpha=12.3^\circ\), \(L=3\) мм, \(d_a=1.55\) мм |

## E. Кинетика, гибрид NS–DSMC, микросопла

| # | Работа | Зачем |
|---|--------|--------|
| E1 | Bird G.A. *Molecular Gas Dynamics and the Direct Simulation of Gas Flows*. Oxford, 1994 | DSMC, параметр распада континуума \(P\) |
| E2 | Ivanov M.S., Markelov G.N., Gimelshein S.F. и работы группы ИТПМ (код SMILE) | Первый гибрид NS–DSMC для струи из сопла в разреженную среду |
| E3 | Grabe M. *Numerical simulation of nozzle flow into high vacuum using kinetic and continuum approaches*. DLR STAB, 2008. [PDF](https://elib.dlr.de/68421/1/stab2008_paper_grabe.pdf) | Критерий \(B\approx 0.03\), сопряжение CFD–DSMC |
| E4 | Sharipov F. обзоры по течению разреженного газа через отверстия и сопла (J. Phys. Chem. Ref. Data / Vacuum) | \(C_d(\mathrm{Kn})\) когда континуум уже не работает |
| E5 | Диссертации ИТПМ/ИТФ: Сковородко П.А. *Стационарное истечение струи релаксирующего газа в вакуум*, 1977; работы Реброва А.К., Ярыгина В.Н. | Русская школа вакуумных струй |

## F. Сопла Лаваля / ракетные контуры (если сверхзвук нужен внутри)

| # | Работа | Зачем |
|---|--------|--------|
| F1 | NASA TP-3576 / TM-1999-209241. High-area-ratio modified Rao, координаты на fig. 6 | Большой вакуумный контур, \(ε=1025\) и 440 |
| F2 | Hunter C.A. *Experimental, theoretical, and computational investigation of separated nozzle flows*. AIAA 98-3107 / NASA. [NTRS](https://ntrs.nasa.gov/citations/20040090513) | 2D CD, NPR 1.25–8.8 — **перерасширение**, не вакуум |
| F3 | Stark R., Frey M., Hagemann G. (DLR P6.2) TIC nozzles, area ratio 20.66 | Отрыв, side loads |
| F4 | Lorenz et al. *Characterization of supersonic and subsonic gas targets…* Matter Radiat. Extremes 4, 015401, 2019. [doi:10.1063/1.5081509](https://doi.org/10.1063/1.5081509) | Оцифрованный профиль de Laval, есть [Gmsh-генератор](https://github.com/ctrea99/meshGenerator) |

## G. Учебники и интерактив

| # | Ресурс | Зачем |
|---|--------|--------|
| G1 | NASA GRC *Mass Flow Choking*. [grc.nasa.gov](https://www.grc.nasa.gov/www/k-12/airplane/mflchk.html) | Формула \(\dot m_*\), \(A/A^*\) |
| G2 | Virginia Tech *Converging-Diverging Nozzle Simulator*. [devenport.aoe.vt.edu](https://devenport.aoe.vt.edu/aoe3114/CD%20Nozzle%20Sim/) | Режимы CD-сопла vs \(p_b/p_c\) |
| G3 | OpenFOAM Spoken Tutorial: *Flow in a Convergent-Divergent Nozzle* (`rhoCentralFoam`). [script](https://script.spoken-tutorial.org/index.php/OpenFOAM-version-7/C3/Flow-in-a-Convergent-Divergent-Nozzle/English) | Как собрать осесимметричный клин |
| G4 | Wikipedia *Choked flow*. [en.wikipedia.org](https://en.wikipedia.org/wiki/Choked_flow) | Быстрая справка по запиранию |
