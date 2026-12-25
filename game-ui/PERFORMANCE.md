# Desktop performance measurements

The initial tests compare the first round of changes with commit `b8aedd09`. The follow-up compares the two rounds directly. Both use synthetic archives, Python 3.12 under WSL, Node 24 and headless Chrome on Windows. Timing varies with storage and browser load.

## Launcher and saved runs

| Operation | Before | After |
| --- | ---: | ---: |
| Start a fresh server and receive its first HTML response | 1.70 s | 1.40 s |
| Refresh 100 runs on Linux storage | 2.27 ms | 1.61 ms |
| Refresh 1,000 runs on Linux storage | 23.35 ms | 15.62 ms |
| Refresh 5,000 runs on Linux storage | 124.87 ms | 80.19 ms |
| Refresh 5,000 runs through the local HTTP API | 127.68 ms | 81.25 ms |
| Refresh 100 runs on a Windows drive through WSL | 2.87 s | 0.44 s |

The table uses medians of five trials. Each launch starts a new process with the operating system's file cache left intact. The HTML time excludes browser rendering and first model display. Each synthetic run has a small saved metadata file and no coordinates. The first scan populates the index before the timed refreshes.

On the 5,000-run HTTP test, mean server CPU time per request fell from 130 to 81 ms. The benchmark process reached 58.8 MiB before and 57.3 MiB after during the archive test. Eight initial reads determine whether four concurrent workers are useful. The timing excludes sorting the folder names.

Three paired comparisons of the bundled viewer example measured a median first response of 10.69 s before and 10.65 s after under load. Importing the display libraries accounts for most of that wait. Across 20 subsequent requests per trial, median trial averages fell from 44.3 to 30.7 ms and CPU time from 19.3 to 2.4 ms per request. Each request still reads the source file.

## Desktop navigation

Each cell shows the median and 95th percentile in milliseconds. Each statistic is the median of three trials with 20 interactions per trial. The tests alternate the order of the baseline and updated clients. A switch brings the existing Results or PDF window to the front. Filtering alternates between all runs and a 10% match.

| Saved runs | Switch before | Switch after | Filter before | Filter after |
| ---: | ---: | ---: | ---: | ---: |
| 100 | 25.9 / 37.3 | 25.9 / 54.5 | 4.3 / 51.1 | 4.4 / 22.9 |
| 1,000 | 47.0 / 58.3 | 25.4 / 37.8 | 13.6 / 20.4 | 5.2 / 10.0 |
| 5,000 | 202.7 / 235.4 | 43.7 / 66.1 | 52.2 / 96.9 | 10.9 / 18.5 |

The three initial trials met the 100 ms target for warm switches and filters. At 100 runs, typical switch time stayed flat and the slower switches took longer. The large-list layout optimization begins at 256 rows. In separate stress runs during dependency loading, individual frames sometimes took several seconds. The target does not hold under every load.

| Saved runs | Browser startup before → after | First Results list before → after | First PDF list before → after |
| ---: | ---: | ---: | ---: |
| 100 | 632 → 636 ms | 174 → 169 ms | 28 → 29 ms |
| 1,000 | 279 → 307 ms | 107 → 114 ms | 61 → 173 ms |
| 5,000 | 280 → 284 ms | 161 → 103 ms | 254 → 54 ms |

The 100-run test starts in a fresh browser profile. Later sizes reuse static resources. Browser startup includes the synthetic library, initial viewer layout and fonts. List timing ends after the next frame with the expected rows. After separating viewer startup, the first PDF visit at 1,000 runs still varied from 56 to 198 ms before and 36 to 197 ms after. A consistent first-visit improvement at that size remains unproven.

To repeat the browser test, start the desktop launcher and run the following from the repository root with the browser executable and launcher port for that session.

```powershell
node game-ui/smoke.mjs "$env:CHROME_BINARY" 4176 --performance
```

The test uses a temporary profile and synthetic catalogue. It checks keyboard focus on the last PDF row, filtered selections, bulk actions, following the current run, Back and Forward navigation and access to the final saved run. It also checks that changing languages updates previously hidden captions and that replacing an archive during preparation preserves the new run order.

### Follow-up on large archives

The follow-up moves the saved-run picker before restoring window scroll positions. It translates saved-run captions only when their language changes and leaves names untouched. The app keeps selections by run ID and excludes generated checkboxes from browser autofill. Automatic rotation combines any 25 ms steps due at the next browser frame into one draw. Movie export still controls its own frames.

Two launchers served the same local code with either the previous or updated browser files. Three paired trials alternated which version went first. These figures use the same median and 95th percentile method as above. Compare within this table because the earlier tests ran under different load.

| Action | Previous median / p95 (ms) | Updated median / p95 (ms) |
| --- | ---: | ---: |
| Switch windows, 100 runs | 25.1 / 40.7 | 25.5 / 38.0 |
| Switch windows, 1,000 runs | 26.3 / 53.0 | 27.8 / 45.7 |
| Switch windows, 5,000 runs, English | 76.5 / 111.9 | 48.3 / 69.0 |
| Switch windows, 5,000 runs, Québec French | 118.3 / 161.4 | 54.1 / 80.6 |
| Filter Results, 5,000 runs, English | 14.7 / 40.4 | 18.8 / 52.7 |
| Filter Results, 5,000 runs, Québec French | 36.9 / 100.6 | 17.5 / 25.6 |
| Filter PDF runs, 5,000 runs, English | 21.0 / 25.5 | 17.0 / 23.3 |
| Toggle one PDF checkbox, 5,000 runs | 9.1 / 36.7 | 7.8 / 15.8 |

At 5,000 runs the median synchronous switch time in English fell from 63.5 to 31.3 ms. The table also includes waiting for the next frame and layout. Switching smaller archives took about the same time. Filtering English Results was 4.1 ms slower at the median.

| Saved runs | Browser startup before → after | First Results list before → after | First PDF list before → after |
| ---: | ---: | ---: | ---: |
| 100 | 1,053 → 1,027 ms | 205.4 → 265.4 ms | 219.8 → 30.4 ms |
| 1,000 | 403 → 421 ms | 183.0 → 189.4 ms | 172.8 → 44.3 ms |
| 5,000 | 401 → 392 ms | 203.9 → 185.5 ms | 90.4 → 84.9 ms |

These are medians of three visits with rotation enabled. The browser always opens Results immediately before PDF. The first frame can delay either window, so the large differences for individual first visits may vary. At 1,000 runs, the first PDF click itself took 18.0 ms before and 18.5 ms after. In a separate test with eight visits per version at that size, changing just the rotation timing reduced the longest observed first PDF opening from 201 to 110 ms.

## Handoff preview and export

| Preview size | Before | After |
| --- | ---: | ---: |
| 100 records | 300 ms | 39 ms |
| 1,000 records | 3.10 s | 0.41 s |
| 5,000 records | 20.48 s | 2.15 s |

The preview test expands one synthetic saved record into distinct IDs with ten entries each. It times building and scrubbing the response from an existing review, excluding disk reads, transport and browser rendering. It uses one baseline run per size and the median of three updated runs. At 5,000 records, the first separate comparison peaked at 244.1 MiB before and 244.8 MiB after.

A small ZIP export including the final integrity checks took 977 ms before and 949 ms after, using five trials after warm-up. The small difference is within run-to-run variation. In a separate two-run comparison, both languages retained the same 34 archive members in the same order. Preview data, workbook cell values, extracted PDF text and other payloads matched. The recipient guide changed as intended. The comparison excluded variable document metadata and the corresponding manifest hashes and sizes.

## Resource limits

The launcher budgets 224 MiB for viewer payloads and 16 MiB for the current serialized catalogue. The open report dialog budgets an estimated 16 MiB for reusable previews and clears them on close. These limits cover cached data only. Live objects, browser layout, graphics resources and work in progress use additional memory. No new cache is written to disk.

For archives with at least 256 runs, browsers with idle time can prepare up to 5,000 picker options and PDF checkboxes in memory, in batches of at most 256. Opening a view immediately completes any remaining work, including all runs beyond 5,000. Replacing the archive discards any unused controls.

## Verification

The offline guide reads at most four files concurrently and one block per file at a time. A successful automatic folder check is required for a final readiness message. Manual verification remains available. The workbook test exercises 15,001 messages and verifies every page in order, with a maximum of 50 messages on screen.

The test runs covered 132 desktop tests, 128 archive and report tests, 26 JavaScript tests and four configuration entry points. Three entry-point help commands exceeded the five-minute timeout on the mounted drive. All four passed with matching dependency files temporarily cached on native WSL storage, using the same test assertions and timeouts. All four configurations also composed directly in the original environment.
