# Earth-to-Moon Mission | STK Astrogator

[![The spacecraft approaching lunar periapsis in the STK Moon-centered 3D view](figures/stk/08b_Lunar_approach.png)](https://github.com/Ahmed-Farahat-1/Mission-to-the-moon/releases/download/v1.0/01_STK_Multiview_Full_Mission.mp4)

**[Watch the full mission](https://github.com/Ahmed-Farahat-1/Mission-to-the-moon/releases/download/v1.0/01_STK_Multiview_Full_Mission.mp4)** · [Read the engineering report](reports/01_Main_Academic_Report.pdf) · [Download the numerical workbook](data/mission.xlsx) · [Browse the scenario](scenario/)

A spacecraft leaves a 200 km Earth parking orbit, reaches the Moon in **4.101834 days**, and enters a **100 km polar lunar orbit**. The design objective was to capture the spacecraft with a nearly tangential impulse and keep its orbit within the specified altitude, eccentricity and inclination limits for 72 hours.

## Flight sequence

| Phase | Event and design choice |
|---|---|
| Earth parking | Initialize a circular orbit inclined 28.5° on 1 January 2027 at 00:00 UTC. Coast for 6789.047 s to reach the departure point. |
| Translunar injection | Apply a prograde impulse at 01:53:09.047 UTC. The parking-orbit plane and burn epoch set the encounter geometry. |
| Transfer | Propagate with the Astrogator CisLunar model. Switch to the lunar approach segment at 300000 km Earth-centered range. |
| Lunar approach | Target periselene radius and the orientation of the incoming angular momentum using Moon-relative states. |
| Capture | Reduce lunar speed from 2.445144 to 1.633504 km/s at periapsis on 5 January 2027 at 04:19:47.547 UTC. |
| Polar coast | Propagate for 72 hours through 8 January and check the orbit against the lunar equator. |

## Departure and capture in STK

| Earth-centered departure | Moon-centered polar orbit |
|---|---|
| [![Parking orbit and red departure arc](figures/stk/04_Earth_parking_orbit.png)](https://raw.githubusercontent.com/Ahmed-Farahat-1/Mission-to-the-moon/main/videos/02_STK_Earth_Orbit_Closeup.mp4) | [![Lunar polar orbit in two synchronized views](figures/stk/11_Final_polar_orbit.png)](https://raw.githubusercontent.com/Ahmed-Farahat-1/Mission-to-the-moon/main/videos/08_STK_Polar_Orbit_Multiview.mp4) |

[![Native spacecraft camera during lunar approach](assets/tracking.gif)](https://raw.githubusercontent.com/Ahmed-Farahat-1/Mission-to-the-moon/main/videos/05_STK_Spacecraft_Tracking.mp4)

*Spacecraft tracking during lunar approach. Select the preview to open the recording.*

## What changed during targeting

The two-body reference predicted a 4.977955-day flight. The numerical design added 8.656 m/s at injection and reached lunar periapsis about 21 hours earlier. The Moon’s motion and the desired arrival plane both influenced the selected departure geometry.

An early STK Differential Corrector trial drove both angular errors below 0.002° while its endpoint fell below Earth’s surface. The corrected design used an external Python shooting solver with STK Astrogator propagation. It adjusted parking RAAN, coast duration and injection magnitude through a lunar waypoint, an incoming B-plane target and a periapsis target. The acceptance checks included surface clearance, capture energy and orbital stability.

| Transfer geometry | Targeting history |
|---|---|
| [![Two-body reference compared with propagated flight](figures/plots/04_Transfer_comparison.png)](figures/plots/04_Transfer_comparison.png) | [![Angular and physical residual histories](figures/plots/06_Targeting_convergence.png)](reports/04_Targeting_and_Convergence.pdf) |

## Verified results

| Quantity | Validated value |
|---|---:|
| Translunar injection | 3140.001 m/s |
| Lunar orbit insertion | 811.640 m/s |
| **Total modeled impulse** | **3951.641 m/s** |
| Lunar arrival altitude | 100.00003 km |
| Mean altitude over 72 h | 100.255 km |
| Lunar altitude range | 91.748–108.895 km |
| Maximum refined eccentricity | 0.00497079 |
| Lunar-equatorial inclination | 89.784°–90.000° |

Eccentricity came closest to its limit of 0.005. The refined peak left a margin of 0.00002921. The checks cover the modeled three-day coast. The impulse budget begins in parking orbit and excludes launch, finite-burn losses, corrections, reserves and stationkeeping.

| Lunar altitude | Eccentricity and inclination |
|---|---|
| [![Altitude over 72 hours](figures/plots/14_Lunar_altitude.png)](data/csv/lunar_stability.csv) | [![Lunar orbital elements over 72 hours](figures/plots/15_Orbital_elements.png)](reports/05_Numerical_Data_and_Validation.pdf) |

## Mission recordings

Select a thumbnail to open the MP4. The [video index](videos/) includes individual download links and durations.

| Full mission · four synchronized views | Earth parking orbit |
| --- | --- |
| [![Full mission · four synchronized views](assets/01.jpg)](https://github.com/Ahmed-Farahat-1/Mission-to-the-moon/releases/download/v1.0/01_STK_Multiview_Full_Mission.mp4) | [![Earth parking orbit](assets/02.jpg)](https://raw.githubusercontent.com/Ahmed-Farahat-1/Mission-to-the-moon/main/videos/02_STK_Earth_Orbit_Closeup.mp4) |
| Translunar injection | Translunar coast |
| [![Translunar injection](assets/03.jpg)](https://raw.githubusercontent.com/Ahmed-Farahat-1/Mission-to-the-moon/main/videos/03_STK_TLI_Departure.mp4) | [![Translunar coast](assets/04.jpg)](https://raw.githubusercontent.com/Ahmed-Farahat-1/Mission-to-the-moon/main/videos/04_STK_Translunar_Coast.mp4) |
| Spacecraft tracking | Lunar approach |
| [![Spacecraft tracking](assets/05.jpg)](https://raw.githubusercontent.com/Ahmed-Farahat-1/Mission-to-the-moon/main/videos/05_STK_Spacecraft_Tracking.mp4) | [![Lunar approach](assets/06.jpg)](https://raw.githubusercontent.com/Ahmed-Farahat-1/Mission-to-the-moon/main/videos/06_STK_Lunar_Approach.mp4) |
| Lunar orbit insertion | Polar orbit · multiple views |
| [![Lunar orbit insertion](assets/07.jpg)](https://raw.githubusercontent.com/Ahmed-Farahat-1/Mission-to-the-moon/main/videos/07_STK_Lunar_Orbit_Insertion.mp4) | [![Polar orbit · multiple views](assets/08.jpg)](https://raw.githubusercontent.com/Ahmed-Farahat-1/Mission-to-the-moon/main/videos/08_STK_Polar_Orbit_Multiview.mp4) |

## Open and reproduce the scenario

1. [Download the project ZIP](https://github.com/Ahmed-Farahat-1/Mission-to-the-moon/archive/refs/heads/main.zip) and extract it. Keep the files inside `scenario/` together.
2. In STK 12.1 with Astrogator, choose **File → Open** and select [Earth_tomoon.sc](scenario/Earth_tomoon.sc). The public copy uses the installed Earth imagery and relative output directories.
3. Open **Satellite1 → Properties → Basic → Orbit** and expand **Lunar Targeting**. The saved controls are RAAN 337.622694°, coast 6789.047315 s and injection 3.140000951 km/s.
4. In a working copy, select **Run nominal sequence** and execute the MCS. Check the lunar periapsis event and the 259200 s final coast. Compare all seven endpoints with [segment_events.csv](data/csv/segment_events.csv).
5. Reset the animation and play forward. The [figure atlas](reports/03_Simulation_Figures.pdf) and recordings show the additional presentation cameras.

## Engineering documents

- [Main Academic Report](reports/01_Main_Academic_Report.pdf)
- [STK Original Reports](reports/02_STK_Original_Reports.pdf)
- [Simulation Figures](reports/03_Simulation_Figures.pdf)
- [Targeting and Convergence](reports/04_Targeting_and_Convergence.pdf)
- [Numerical Data and Validation](reports/05_Numerical_Data_and_Validation.pdf)
- [Supplementary Appendices](reports/06_Supplementary_Appendices.pdf)

## Repository guide

| Directory | Contents |
|---|---|
| [scenario](scenario/) | Validated STK scenario, spacecraft ephemeris, Moon object and vector templates |
| [reports](reports/) | Public academic report and five engineering supplements |
| [figures](figures/) | [Native STK screenshots](figures/stk/) and [scientific plots](figures/plots/) |
| [data](data/) | [Workbook](data/mission.xlsx), [CSV exports](data/csv/), [trajectory](data/csv/trajectory.csv), [shooting history](data/csv/shooting.csv) and validation records |
| [scripts](scripts/) | Original design, export and analysis routines adapted to the repository paths |
| [videos](videos/) | Phase recordings and direct link to the [full mission release](https://github.com/Ahmed-Farahat-1/Mission-to-the-moon/releases/tag/v1.0) |
| [assets](assets/) | Thumbnail images and animated preview |

The STK automation scripts require the matching STK Python API and an active desktop session. Use a disposable working copy for scripts that change controls or write exports. The analysis scripts use NumPy, SciPy, pandas and Matplotlib.

## Author

**[Ahmed Farahat](https://github.com/Ahmed-Farahat-1)**  
Master's Student — Aeronautical and Astronautical Science and Technology  
Beihang University (BUAA)
