# Data

The sources were read on 26 December 2026. The tables are plain CSV files. Positions are in degrees, dates in Universal Time.
Red is band 5 of Landsat 2 and 3 and band 2 of Landsat 4 and 5 (0.6 to 0.7 micrometres), near infrared band 7 or 4 (0.8 to 1.1). The index is the
difference of near infrared and red divided by their sum. A value that is missing is written as `nan`.

## The site

| File | Rows | Contents |
|---|---:|---|
| `pictures.npz` | 44 arrays | Raw counts of red and near infrared, 360 by 360 cells of 60 m around the site for 19 images, 330 by 330 cells for three images of the forest fire near Noyabrsk. 0 means no data |
| `pictures.csv` | 22 | For each of these images: satellite, scene, use, map zone (EPSG code), corner of the array, gain and offset from counts to reflectance, and the image to which it was fitted |
| `lines.csv` | 282 | Corner points of the pipelines and power lines near the site from the map, and of the pit and its roads as drawn from an image |
| `catalogue.csv` | 142 | All scenes of the site from 1975 to 1985: cloud, height of the sun, whether the ground can be recognised, and how that was found |
| `partings.csv` | 10 | The places between Urengoy and Perm where the first line of 1420 mm on the northern route leaves its older neighbours by more than 200 m |
| `figure_1.csv` | 45 | The lines of the sketch in Figure 1, in km from the centre |
| `bursts.csv` | 3 | Burnt and heated ground of three pipeline bursts in Canada, with the diameter and the pressure of the pipe |
| `noaa7_passes.csv` | 10 | Clear passes of NOAA-7 on 10 and 11 March 1982: nearest sample, angle, distance of samples and lines, highest excess at 3.7 micrometres in W/(m2 sr um), and the share of the ground that was seen for errors of position of 1, 2 and 4 km and fields of view of 1.4 and 1.5 thousandths |

## Along the lines

| File | Rows | Contents |
|---|---:|---|
| `line_measures.npz` | 22 arrays | Values at points 120 m apart, described below |
| `profiles.npz` | 5 arrays | Red light across the mapped lines for each piece of 2 km: 101 distances from 3000 m on one side to 3000 m on the other, in ten thousandths of reflectance above the median, cut at 200. -999 means no data |
| `large_patches.csv` | 239 | Places with a patch of 40 ha or more: position, size, distance from the line, the two images, the index against the surroundings in all clear summer images, and what was seen by eye |
| `coverage.csv` | 479 | Pieces of 8 km of the two trunk lines and the branch to Ukhta: number of pairs of images, share of forest, share with data, and whether the piece could be judged. South of 57.5 N a judgement is weak |
| `tobolsk_places.csv` | 191 | The same as `large_patches.csv` for patches of 4 ha or more within 100 km of Tobolsk, for three searches |
| `tobolsk_coverage.csv` | 25 | The pieces of 8 km near Tobolsk |
| `figure_2.csv`, `figure_2_map.csv` | 301, 488 | The curves and the map of Figure 2. The map is in km from 60 N, 68 E |

In `line_measures.npz` the arrays that begin with `t_` hold the two-sided fall of the index and the rise of red (`t_fall`, `t_red`) for the image pair `t_set` (a
place in `sets`), the day `t_day` and the step `t_step`. Those that begin with `h_` hold the losses in half discs of 390 m on the weaker side:
index (`h_first`), near infrared (`h_near_infrared`), and index in units of the scatter (`h_second`), for the route `h_route` (a place in `routes`), the step
`h_step`, the day `h_day` and the years `h_years` (0 for 1982 and 1983, 1 for 1984 and 1985). Those that begin with `c_` say for each piece of 2 km (`c_piece`)
where the strongest strip lies and how strong it is there and within 150 m of the mapped line. `site_step` is the step of the site on the northern line.

## Fires

| File | Rows | Contents |
|---|---:|---|
| `fire_looks.csv` | 23 | Nights, mornings and afternoons used in each month of 1982, clear looks per place near a line, and the number of fires near the lines and 30 to 60 km away |
| `hot_cells.csv` | 32 | Warm places within 15 km of a line: position, distance, temperatures at 3.7 and 11 micrometres in K, and the likely reason |
| `tobolsk_passes.csv` | 34 | Night passes over Tobolsk in April 1982: distance of the sun from the zenith, number of elements, and the highest excess near the line |

## Sources and terms

- **Landsat 2 to 5**, scanner MSS, Collection 2, Level 1, U.S. Geological Survey, [doi:10.5066/P9AF14YV](https://doi.org/10.5066/P9AF14YV), public domain, obtained
  from the Microsoft Planetary Computer.
- **OpenStreetMap**, contributors to [openstreetmap.org](https://www.openstreetmap.org/copyright), Open Database License. This holds for `lines.csv`, `partings.csv`,
  `figure_1.csv`, `figure_2_map.csv` and the positions in `coverage.csv` and `tobolsk_coverage.csv`.
- **NOAA climate data records**: the orbits of NOAA-7 with cloud and radiation properties, [doi:10.7289/V5HT2M8T](https://doi.org/10.7289/V5HT2M8T), AVHRR Polar Pathfinder,
  [doi:10.25921/x2x1-jr34](https://doi.org/10.25921/x2x1-jr34), and PATMOS-x, [doi:10.7289/V5X9287S](https://doi.org/10.7289/V5X9287S). Their entries allow free use and ask for a citation. Only numbers derived from them are given.
- **Bursts**: Table 3.1 of report [GRI-00/0189](https://www.phmsa.dot.gov/sites/phmsa.dot.gov/files/docs/technical-resources/pipeline/gas-transmission-integrity-management/61586/gri-00-0189-model-sizing-hcas-natural-gas-pipelines.pdf) by M. J. Stephens (2000).
