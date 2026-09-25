# Контуры сопел

Скрипт [`generate_nozzles.py`](generate_nozzles.py) строит меридиональную
стенку \(r(x)\) (мм) для четырёх семейств, которые разобраны в
[`docs/obzor-sopel-cfd.md`](../docs/obzor-sopel-cfd.md).

```bash
python3 geometry/generate_nozzles.py -o geometry/contours
```

На выходе в `contours/`:

| Файл | Сопло | Откуда размеры |
|------|--------|----------------|
| `iso9300_toroidal_d10mm.*` | ISO 9300 toroidal, \(d_*=10\) мм, \(\beta=6^\circ\) | Kreuzová 2024 |
| `iso9300_cylindrical_d1mm.*` | ISO 9300 cylindrical, \(d_*=1\) мм, \(\beta=5^\circ\) | Lambert / IMEKO 2022 |
| `sonic_lempus_d0p51mm.*` | звуковое, острая кромка | LEMPUS-2, Dubrovin 2024 |
| `sonic_lempus_d1p12mm.*` | звуковое, острая кромка | LEMPUS-2 |
| `orifice_ashkenas_d1mm.*` | тонкая диафрагма \(t/D=0.0266\) | Ashkenas & Sherman 1966 |
| `conical_lempus_d0p24mm.*` | коническое Лаваля \(12.3^\circ\) | Zarvin / Dubrovin, \(d_a=1.55\) мм |
| `all_nozzles.svg` | все контуры в мм | мелкие сопла почти не видны |
| `all_nozzles_normalized.svg` | те же контуры в \(x/d_*\), \(r/d_*\) | удобно сравнивать форму |
| `index.json` | метаданные | |

CSV: `x_mm, r_mm, segment`. Файл `.xy` — две колонки для сплайна в
Fluent / gmsh. Ось \(x=0\) — геометрическое горло, \(x>0\) — вниз по потоку.

Входную форкамеру в контур не включают: её рисуют в сетке как цилиндр
диаметром \(\ge 4d_*\) слева от первой точки.
