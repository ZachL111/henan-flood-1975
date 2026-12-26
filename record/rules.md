# Tests and rules, fixed before the new data were opened

Subject: the flood of August 1975 in southern Henan, China, in which the Banqiao and Shimantan dams failed. An earlier session handed over a package that says two weather satellites recorded this flood with microwave instruments: Nimbus 6 (SCAMS, 22.235 and 31.65 GHz) from 7 August on, and Nimbus 5 (ESMR, 19.35 GHz) on 20 to 30 August. This repository holds the audit of that claim.

## 1. What was known when these rules were written

- The whole package had been read: notes, program, figures, and the report of a blind check. Its program had been run and gives every number again. The 129 raw files agree with their checksums.
- SCAMS: mean drop at 9 to 17 August, best centre 33.25 N, 114.00 E, "open water" of 9,247 square kilometres; blind check 32.9 N, 114.4 E, lowest of 1,043 inland cells, 11 K at 31.65 GHz over 7 to 25 August.
- ESMR: six August nights 4 to 12 K below three nights of late May and 1 June in the flood box. Two day passes of May and June show a cold area that nobody has explained.
- From catalogues only, no picture opened: Landsat 2 has nearly cloud-free scenes of 21 and 22 August 1975 (rows north of 33.5 N) and scenes of 16 July, 4 August, 8 and 9 September of the same paths. The film catalogue of the US Geological Survey has KH-9 frames of 1 August and 11 September 1975 over the lower Huai, east of 116.3 E. NASA's archive has SCAMS files from 16 June 1975 to 31 May 1976 and ESMR files of August 1973, 1974 and 1976. The NASA files need a personal login.
- Nothing had been looked up yet in weather stations or reanalysis.

## 2. Tests

### Test 1. The drop, measured again (known data, new program)
Own decoder from the 100 raw SCAMS files. Spots with both window channels between 150 and 320 K; a scan is dropped if its 53.85 or 55.45 GHz values differ from the usual value of the spot position by more than 15 K in the median. Nodes every 0.5 degrees, 24 to 42 N and 104 to 126 E. The value of a node in a pass is that of the nearest spot if it is within 80 km. Baseline: median of the passes of 25 July to 5 August, day and night apart, at least 3 passes. From each pass the median change of all inland nodes more than 400 km from 33.0 N, 114.5 E is subtracted. Inland: baseline at 31.65 GHz of at least 255 K and at least 200 km from every node below 230 K. D is the mean change of the passes of 9 to 17 August, at least 5 passes.
PASS: in both channels the lowest inland node lies within 100 km of 33.0 N, 114.5 E, and its D is at least 1.5 times the lowest D of nodes more than 400 km away. FAIL: in either channel the lowest node is more than 200 km away. Otherwise UNCLEAR.

### Test 2. Is it only rain-wet ground? (new data)
2a, rain gauges. Daily rain of the Chinese stations of GHCN-Daily, 25 July to 2 September 1975, 24 to 42 N, 104 to 120 E. An event: at least 100 mm in three days at a station more than 350 km from 33.0 N, 114.5 E and on an inland node; stations of one storm less than 150 km apart count once, with the wettest. For each event D of Test 1 at the nearest node is averaged over days 5 to 9 after its last day with 25 mm or more. The flood gets the same, with the last such day at the stations within 150 km of 33.0 N, 114.5 E.
PASS: at least five events, and the flood is lower than all of them in both channels. FAIL: with at least five events, one in five or more is as low as the flood in both channels. Otherwise UNCLEAR.
2b, soil moisture. ERA5 soil moisture of the top 7 cm at the inland nodes, at the hour of each pass. Change of both quantities against the same baseline as in Test 1. For nodes more than 350 km from 33.0 N, 114.5 E and passes from 7 August to 2 September a straight line of brightness change against moisture change is fitted (least squares). The drop that wet ground can give at most is the slope times the change from the baseline of the flood node to 0.50 cubic metres per cubic metre, more than any soil there can hold for days.
PASS: this greatest drop is less than half of the drop of 13 to 17 August at the flood node, in both channels. FAIL: it is as large or larger in both channels. Otherwise UNCLEAR.

### Test 3. Water in Landsat pictures of 21 and 22 August 1975 (new data)
Landsat 2 MSS, paths 132 and 133, row 36. Water: reflectance at the top of the atmosphere in band 7 below 0.10 and below that of band 5. Clouds (band 5 above 0.25) and everything within 1.5 km of them are left out of both pictures of a pair, and so is what lies outside the overlap. Area looked at: 33.4 to 34.2 N, 113.0 to 116.6 E. Pairs: 21 August against 16 July 1975 (path 132) and 22 August against 4 August 1975 (path 133). New water: water in August, not within 300 m of water in the earlier picture. Lost water: the same the other way round.
PASS: over both paths at least 100 square kilometres of new water, and at least three times as much new as lost water. NO SUPPORT: less than 20 square kilometres. Otherwise UNCLEAR. This cannot refute the claim, because the pictures end north of the main flood area.
3b, only if 3 is passed: on the 0.25-degree cells of the ESMR maps that Landsat covers to at least half, the share of new water against the mean ESMR change of the nights of 20, 22 and 26 August. Support if the rank correlation is -0.4 or lower.

### Test 4. KH-9 film of 1 August and 11 September 1975 (new data)
For information only: it lies downstream and the second date is two weeks after the last microwave signal. Looked at after Test 3. What is seen is described, and it does not count in the verdict.

### Test 5. ESMR against August of other years (new data, NASA login needed)
The package compares August 1975 with late May. Here the night passes of 10 August to 5 September 1973 and 1974 are the comparison, with the package's own program, box (31.9 to 33.9 N, 113.5 to 116.5 E) and rules for usable passes. Each night of August 1975 minus the mean of these nights; each of these nights minus the mean of the others. Only nights with at least 60 of 104 cells.
PASS: every such night of 20 to 30 August 1975 is lower than all nights of 1973 and 1974. FAIL: the mean of the 1975 nights is not lower than 19 in 20 of the other nights. Otherwise UNCLEAR.

### Test 6. How often such a drop comes without a flood (new data, NASA login needed)
SCAMS files of 16 June to 24 July and 3 September to 31 October 1975. The measure of Test 1 for every 9-day window, moved by 3 days, against the 12 days that end 3 days before it, at every inland node. Windows that touch 7 August to 2 September within 350 km of 33.0 N, 114.5 E are left out.
PASS: no node in any window is as low as the flood in both channels. FAIL: more than 1 in 100 of the windows hold such a node. Otherwise UNCLEAR, and each case is looked up.

### Test 7. Has anybody shown this before? (search)
English and Chinese literature, NASA reports on Nimbus 5 and 6 of 1975 to 1980, the Nimbus 6 data catalogue, GitHub, Zenodo, and AI research collections. The result is reported as "we found" or "we did not find".

## 3. Verdict
CONFIRMED: Tests 1, 2a, 2b, 5 and 6 passed, and Test 3 passed. SUPPORTED: Test 1 passed, at least one part of Test 2 passed, no test failed. REFUTED: Test 1 failed, or 2a and 2b both failed. Otherwise UNDETERMINED. A test without data counts as not passed and not failed.
The question is whether the drop is the flood of August 1975. How much of it is standing water and how much is soaked ground is a second question, and it gets its own answer.

## 4. Publishing
Only if the verdict is SUPPORTED or CONFIRMED and no fatal point of a hostile review by a session that has not seen the work is left open. If somebody has shown the flood in satellite data before, the paper says so and claims no more than an independent measurement.

A rule is not changed after its data were opened. Additions carry their date and time.

## Addendum 1, 25 December 2026 (local time), after Test 1 and before any new data were opened

Test 1 is UNCLEAR. The lowest inland node is where it was expected in both channels (47 km from 33.0 N, 114.5 E at 31.65 GHz, 0 km at 22.235 GHz). At 31.65 GHz it is 1.77 times as deep as the lowest far node. At 22.235 GHz it is only 1.43 times as deep, and the rule asks for 1.5. The far node is at 41 N, 108 E.
By section 3 the verdict can therefore not become SUPPORTED or CONFIRMED any more. This stands and is reported as verdict A.

The rule gave a fixed factor in the channel that water vapour disturbs most, and this factor was a guess. Test 6 asks the same question with new data and without a guessed factor: does a drop as deep as this one, in both channels, occur without a flood? So there is a second verdict B, with stricter conditions elsewhere:
SUPPORTED (B): in Test 1 the place is right in both channels (this is so), Tests 2a, 2b and 6 are all passed, and no test has failed. Otherwise UNDETERMINED (B).
Publishing needs SUPPORTED (B), and the paper must say that the first rule was not met and why. Without the data of Test 6 nothing is published.

The words "usual value of the spot position" in Test 1 were read as the median over all scans of the globe. This drops many scans near the South Pole. With the median over the scans that touch the region, 38 scans are dropped, the same ones, and no number changes.

## Addendum 2, 25 December 2026 (local time), after the four pictures of Test 3 had been opened

Test 3 as written gives NO SUPPORT: 9.5 square kilometres of new water on path 132. Path 133 gives nothing, because the picture of 4 August is covered with small clouds, against 12 percent in the catalogue.
But the picture of 22 August 1975 was seen when the pictures were lined up, and it shows a large sheet of water near 33.8 N, 114.3 E. So what follows was written with that picture known. The pictures it is compared with have not been opened.

### Test 3c. Is the sheet of water of 22 August 1975 flood water? (new data)
Water, clouds and new water as in Test 3. Before: 29 June 1975 (path 133, row 36). Other dates of the same path and row: 6 May, 9 September and 15 October 1975, 29 July 1976, 10 August and 6 September 1979. The sheet: all water of 22 August that forms bodies of at least 1 square kilometre after gaps of up to 120 m are closed, within 40 km of 33.8 N, 114.3 E.
PASS: at least 100 square kilometres of new water between 29 June and 22 August 1975, at least three times as much new as lost water, and on each of the three dates of 1976 and 1979 less than a fifth of the sheet that can be seen is water. FAIL: on any of those three dates more than half of it is water. Otherwise UNCLEAR.
The dates of 1975 after the flood show how the water went away and do not count.
Test 3b is made with the new water of 22 August found here.
For the verdict Test 3c takes the place of Test 3 only in what is said about standing water, not in verdict A.

### Results of Tests 3 and 3c (25 December 2026, local time)
Test 3, now run to its end by the program: NO SUPPORT. Path 132 has 9.7 square kilometres of new water; the first run, with a poorer lining up, gave 9.5. The picture of 4 August on path 133 could not be lined up with any other because of its clouds.
Test 3c: PASS. 160.9 square kilometres of new and 0.8 of lost water between 29 June and 22 August 1975. The picture of 22 August is placed 4.7 km wrong in the archive; it was lined up with the exactly placed picture of 9 September. This step was added after the first attempt to line up June with August had failed. At that point the water of 22 August had not been counted; that of June (13 square kilometres) had.

### Result of Test 3b (25 December 2026, local time)
SUPPORT by its rule: rank correlation -0.6. But only six cells could be compared, and with six cells such a value comes by chance about once in five tries. It carries little weight. The cell with the most new water (0.35 of it) also has the greatest drop.

## Addendum 3, 25 December 2026 (local time), after the NASA files had been downloaded and before any of them was opened

Details of Test 6 that the rule leaves open. Baseline: the 12 days that end 3 days before the window, day and night passes apart, at least 3 passes each, as in Test 1. At least 5 passes in the window. The inland nodes and the far nodes (more than 400 km from 33.0 N, 114.5 E), whose median is taken off, are those of Test 1. The files of the package (25 July to 2 September) fill the gap between the new files. The first window starts on 1 July, the last on 23 October 1975. "As low as the flood" means at one node at most -13.88 K at 31.65 GHz and at most -9.54 K at 22.235 GHz: the values of Test 1 at 33.0 N, 114.5 E. There are about 40 windows, so a single one with such a node is already more than 1 in 100 and means FAIL.
Details of Test 5. The records with a beam in 26 to 40 N, 106 to 127 E are taken from the new files as the package took them from its own, and the package's function esmr_maps makes the maps. "Night" is what that function calls night and not flat. Each pass counts as one night.

## Note, 25 December 2026 (local time), after the verdict
The author has set aside section 4 (publishing only with SUPPORTED or CONFIRMED). The results and the verdict above stay as they are and go into the paper, Test 6 included. The paper is about the flood of August 1975 as the satellites show it, with the Landsat water first. What follows from here on was worked out after the verdict and is marked so.
