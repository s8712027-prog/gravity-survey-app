# 重力巡天 Gravity Survey

**用行星軌道的微小偏差，推算太陽系外圍每個方向還藏得住多重的看不見的天體。**
*How heavy could an unseen body be, in each direction of the outer solar system?* — [English below](#english)

**▶ 打開 App／Open the App：https://s8712027-prog.github.io/gravity-survey-app/**

手機或電腦的瀏覽器打開就能用，可以加到主畫面、離線使用。不營利、免費。

---

## 它做什麼

太陽系外圍如果有一個看不見的大質量天體，它的重力會把行星的軌道拉出極小的偏差。這些偏差已經被探測器測距和望遠鏡定位記錄下來了。這個 App 把這些公開觀測讀成一張天空圖：

- **沒有訊號時**：每個方向給一個 **99% 質量上限**，也就是比這個數字重的天體會被資料排除，錯判機率不超過 1%（單位：地球質量）。
- **有訊號時**：給出最可能的方向和可信圓，同時把黃道鏡像、對蹠和其他沒被排除的區域一起列出。
- **下一步**：建議哪一種新觀測最能縮小可能範圍，並算出那個方向今晚在天上的位置。

所有計算都在你的裝置上完成，上傳的表格不會離開手機或電腦。

## 怎麼用

1. **資料**：勾選內建的真實觀測，或按組合按鈕：
   - **R1**：土星（INPOP）＋冥王星
   - **I**：土星（INPOP）＋冥王星＋火星
   - **J**：土星（JPL）＋冥王星＋火星

   也可以上傳自己的殘差表（見下方格式）。
2. **範圍**：選距離（50、100、200、400、800 AU，或自訂 50–1000 AU），再選天球格（768 個方向，或先 768 再細算 3,072 個方向），以及地球軌道怎麼處理：「測距資料共用一份」（預設）、「視為已知」（原模型）或「每組測距資料各自估」，古柏帶環「一起估環質量」（預設）或「不估」（原模型）（見「限制」）。
3. **計算**：畫出天空圖，可以切換「99% 質量上限」「決定的資料組」「盲區（環）」三種圖層。
4. **點天空圖**：看那個方向的上限隨距離變化，以及哪一組資料決定了上限。
5. **讀出**：看有沒有偵測、方向、可信圓，以及這個結論的可信度標示。
6. **匯出**：每格上限 CSV、全部 JSON、天空圖 PNG、上限曲線 CSV、觀測建議 CSV。JSON 帶著程式與資料的雜湊，結果可以對回版本重算。

## 內建資料

| 資料組 | 種類 | 年份 | 有資料的格 |
|---|---|---|---|
| 土星：卡西尼號正規點（INPOP 團隊） | 測距 | 2006–2017 | 27 |
| 冥王星：照相定位 | 天文定位 | 1914–1995 | 144 |
| 火星：MRO＋奧德賽號 | 測距 | 2002–2013 | 107 |
| 土星：JPL 卡西尼號 | 測距 | 2004–2014 | 90 |

分格：測距每月一格，定位每季一格。完整出處見最後的「資料來源與引用」，App 最後一節也有。

## 上傳自己的殘差表

CSV 或 TSV，第一列是欄名，一列一筆觀測。App 會猜欄位對應，上傳後可以改。

- **時間欄**：十進位年、JD、MJD 或 ISO 日期。
- **殘差**：
  - 測距：一欄，單程距離，單位公尺或 km；
  - 天文定位：兩欄，角秒（赤經 Δα·cosδ 與赤緯 Δδ，或黃經 Δλ·cosβ 與黃緯 Δβ），或黃經、黃緯方向的 km。
- **可不選的欄**：誤差、分組、測站。
- **目標天體**：火星、木星、土星、冥王星。

```
year,res_m
2006.0129,-2.35
2006.0154,-3.32
```

預設會從資料的散佈重估誤差。這比較安全，但會把強而平滑的真訊號一起吃掉。如果你的誤差欄已經包含系統差，可以勾「照我的誤差欄」；App 會再用擬合優度檢查殘差配不配得上你的誤差。

## 驗證過什麼

- 內建的計算和原始研究模型逐項對照過。
- 預先登記的合成測試（先凍結判準再跑）：8/8 通過（在原模型的設定下；預設設定下有偵測時的定位涵蓋率沒有重驗）。
- 例：組合 J、100 AU、768 個方向，預設設定的 99% 上限是 0.0045–18 地球質量（依方向不同，中位數 0.042）；原模型是 0.0078–0.075（中位數 0.028）。
- 和已發表結果對照（Fienga et al. 2020，INPOP19a 對 P9 位置的約束）：算 400 AU 以上的距離時，讀出卡下面會列「黃道上的排除距離」並和這篇並列。內建資料在預設下，黃道上每個方向排除 5 地球質量到約 400–480 AU（這篇是 500–600 AU）；兩邊的排除門檻差很多（這裡 Δχ² 約 6–12，這篇的 χ² 準則約 920），換成同一個門檻時內建資料只到約 210–350 AU，所以 App 的資料比星曆全部資料弱、數字不能直接比。原模型最鬆的方向和這篇最可接受的區域在同一塊天空（黃經約 17°），但兩邊用同一批卡西尼號正規點，沒有資料時最鬆的方向就已經在那裡（資料弧段的幾何），不算獨立的證據；環吸收最多的方向離這篇說環質量被調低的區域約 25°。內建資料在黃經 17° 那條線上往正質量偏得比白雜訊多（R1 原模型照模型自己的雜訊模擬 150 次，只有 1 次排除得一樣近或更近）；短程相關的雜訊、正規點的系統差都還沒排除，App 自己的偵測也沒有偵測到東西。
- 速度：在很舊的 Android 10 平板上，768 個方向 10–16 秒，3,072 個方向 38–64 秒。

## 限制

- **只有一組資料時，方向幾乎定不出來。** 只用一組土星測距的測試裡，主方向可偏約 120°；App 會標示。
- **盲區**：有些方向上，點質量的訊號和古柏帶的一圈環幾乎一樣，分不開。
- **地球軌道的假設影響很大。** 測距量的是地球到目標天體的距離。參考星曆（DE440、INPOP19a）的地球軌道是從資料擬合的，所以預設讓選到的測距資料一起擬合同一份地球軌道（「測距資料共用一份」）；原模型的「視為已知」偏樂觀。共用時，組合 I、J 的上限中位數只比「視為已知」鬆 1.01–1.17 倍；只有一組測距時（R1）等於每組各自估，內建組合在 50–200 AU 中位數鬆約 2.2–4.3 倍。真實星曆擬合地球軌道用的資料比這裡多，真實情況應該在「共用」和「視為已知」之間。
- **古柏帶環**：參考星曆都擬合過古柏帶環的質量（DE440 是 44 AU 一個環），盲區方向的訊號可能已經被吸收。預設讓 44 AU 一個環的質量和攝動體一起估（全部資料共用一份），上限不靠「沒被吸收」這個前提；原模型的「不估」只在沒被吸收的前提下成立。
- **預設和原模型差多少**：同一個像素比，預設的上限中位數是原模型的 R1 約 4.2 倍、I 約 2.1 倍、J 約 1.6 倍（50 AU），幾乎被地球軌道或環吸收的方向鬆到幾十到幾百倍。100 AU 的注入測試，只看注入的訊號時，剛好偵測得到的質量中位數 R1 約 5.3 倍、J 約 1.8 倍。三個組合都沒有偵測。J 在預設下 log Q 2.40，高於全部 40 次翻號、但不到門檻 4.61，這不是偵測（來源見下一條）。
- **各組資料要的環質量是否一致**：環一起估時，細節會列出每組資料各自估的環質量，和「全部資料共用一個環質量」的 e 值。內建的 J 在預設下 E≈560（假設殘差是白雜訊），但照殘差短程相關的估計重算只剩約 42，不到 100，所以不宣稱不一致。J 的 log Q 2.40 在每組各自一份環時降到 −0.73，拿掉火星或土星 JPL 任一組也會消失；但因為不一致沒有成立，來源仍列為未定。R1、I 在兩種地球設定下都沒有證據說不一致（E ≤ 7.1）。
- 只算圓軌道、順行；50 AU 以內太靠近冥王星的軌道，不支援。
- 測過的裝置：舊 Android 10 平板與桌機瀏覽器。iOS 與新手機還沒測。
- 這是推論工具：它說明資料能排除什麼、指向哪裡，本身不是發現的宣稱。

## 資料來源與引用

本 App 不營利、免費使用。內建資料都是已發表的觀測，權利屬原作者與資料提供者；App 只附上先算好的殘差表。用這些資料發表結果時，請引用原始出處：

- **土星：卡西尼號正規點（INPOP 團隊）**：A. Di Ruscio, A. Fienga, D. Durante, L. Iess, J. Laskar, M. Gastineau, "Analysis of Cassini radio tracking data for the construction of INPOP19a: A new estimate of the Kuiper belt mass", A&A 640, A7 (2020), [doi:10.1051/0004-6361/202037920](https://doi.org/10.1051/0004-6361/202037920)。資料取自 INPOP 團隊的 APDB（Astrometric Planetary Data Base），App 內是依這些正規點分月整理的殘差。
- **冥王星照相定位、火星與卡西尼號測距（JPL）**：NASA/JPL Solar System Dynamics. Data retrieved on 2026, October 20. Planetary Observational Data. https://ssd.jpl.nasa.gov
- **火星測距**：A. S. Konopliv et al., Icarus 211, 401–428 (2011), [doi:10.1016/j.icarus.2010.10.004](https://doi.org/10.1016/j.icarus.2010.10.004)
- **土星（JPL）卡西尼號測距**：A. Hees, W. M. Folkner, R. A. Jacobson, R. S. Park, Phys. Rev. D 89, 102002 (2014), [doi:10.1103/PhysRevD.89.102002](https://doi.org/10.1103/PhysRevD.89.102002)
- **星曆與測站資料**：JPL DE440 星曆（R. S. Park, W. M. Folkner, J. G. Williams, D. H. Boggs, AJ 161, 105 (2021), [doi:10.3847/1538-3881/abd414](https://doi.org/10.3847/1538-3881/abd414)）；地球定向與 DSN 測站座標取自 NAIF（JPL）。
- **對照的已發表結果（P9）**：A. Fienga, A. Di Ruscio, L. Bernus, P. Deram, D. Durante, J. Laskar, L. Iess, "New constraints on the location of P9 obtained with the INPOP19a planetary ephemeris", A&A 640, A6 (2020), [doi:10.1051/0004-6361/202037919](https://doi.org/10.1051/0004-6361/202037919)。App 只引用它的表 3，沒有用它的資料。

## 版本與回報

- 目前版本 0.2.9。版本號與程式雜湊顯示在 App「怎麼讀」那一節底部，匯出的 JSON 裡也有。
- 這個倉庫就是網站本身，全是靜態檔，不需要伺服器。
- 問題、建議或想拿它測什麼，歡迎開 Issue。

---

<a id="english"></a>

## English

**Gravity Survey reads tiny deviations in planetary orbits and maps, for every direction of the outer solar system, how heavy an unseen body could still be.**

**▶ Open the App: https://s8712027-prog.github.io/gravity-survey-app/** — runs in any phone or desktop browser, can be added to the home screen and works offline. Non-commercial and free.

### What it does

- **No signal**: a **99% mass upper limit** for each direction. A body heavier than this is excluded by the data, with at most a 1% chance of being wrong (unit: Earth masses).
- **Signal**: the most likely direction and a credible circle, with the ecliptic mirror, the antipode and any other region that is not excluded listed alongside.
- **Next step**: which new observation would shrink the allowed region most, and where that direction is in tonight's sky.

Everything is computed on your device; uploaded tables never leave it.

### How to use

1. **Data**: tick built-in observations, or use a preset — **R1** Saturn (INPOP) + Pluto; **I** R1 + Mars; **J** Saturn (JPL) + Pluto + Mars. Or upload your own residual table.
2. **Range**: 50, 100, 200, 400, 800 AU or any distance from 50 to 1000 AU; 768 or 3,072 sky directions; Earth's orbit shared by the ranging sets (default), known (original model), or fitted by each ranging set; the Kuiper-belt ring mass fitted together (default) or not fitted (original model) (see Limitations).
3. **Compute**: sky map with three layers (99% mass limit, deciding data set, blind spot).
4. **Tap the map**: the limit versus distance in that direction and which data set decides it.
5. **Readout and export**: detection status, direction, credible circles and trust labels; CSV, JSON (with code and data hashes, so results can be recomputed) and PNG.

### Built-in data

Saturn Cassini normal points from the INPOP team (ranging, 2006–2017); Pluto photographic astrometry (1914–1995); Mars MRO + Odyssey ranging (2002–2013); Saturn Cassini ranging from JPL (2004–2014). Ranging is binned monthly, astrometry quarterly.

### Upload format

CSV or TSV with a header row, one observation per row. Time as decimal year, JD, MJD or ISO date. Ranging: one residual column (one-way range, m or km). Astrometry: two columns in arcsec (RA·cosδ and Dec, or ecliptic longitude·cosβ and latitude) or km. Optional error, group and station columns. Targets: Mars, Jupiter, Saturn, Pluto. By default the errors are re-estimated from the scatter, which is safe but also absorbs a strong smooth signal; if your errors already include systematics, tick "Use my error column" and the App checks the goodness of fit.

### Checked

The built-in computation was compared item by item with the original research model; pre-registered synthetic tests (criteria frozen before the run) passed 8/8 (with the original model's settings; localization coverage with the defaults has not been re-checked). Example: preset J at 100 AU, 768 directions, default settings: 99% limits of 0.0045–18 Earth masses depending on direction (median 0.042); the original model gives 0.0078–0.075 (median 0.028). Compared with a published result (Fienga et al. 2020, INPOP19a constraints on the location of P9): when a distance of 400 AU or more is computed, the readout card lists an "exclusion distance on the ecliptic" next to that paper. With the defaults the built-in data exclude 5 Earth masses in every ecliptic direction out to about 400–480 AU (the paper: 500–600 AU); the exclusion thresholds differ a lot (Δχ² of about 6–12 here, about 920 for the paper's χ² criterion), and with the same threshold the built-in data reach only about 210–350 AU, so the App's data are weaker than the full ephemeris data and the numbers are not directly comparable. Under the original model the loosest direction lies in the same part of the sky as the paper's most acceptable zone (ecliptic longitude about 17°), but both use the same Cassini normal points and the loosest direction is already there without any data (the geometry of the data arc), so this is not independent evidence; the direction where the ring absorbs most is about 25° from the zones where the paper reports the ring mass being fitted lower. Along longitude 17° the built-in data lean towards a positive mass more than white noise does (R1, original model: in only 1 of 150 simulations with the model's own noise is the exclusion distance as short); correlated noise and systematics in the normal points are not ruled out, and the App's own detection finds nothing. On a very old Android 10 tablet, 768 directions take 10–16 s and 3,072 directions 38–64 s.

### Limitations

- One data set alone barely constrains the direction (about 120° off in a single-Saturn test); the App flags this.
- In some directions a point mass looks almost the same as a Kuiper-belt ring and the two cannot be told apart.
- The Earth-orbit assumption matters a lot. Ranging measures the Earth–target distance. The reference ephemerides (DE440, INPOP19a) fitted Earth's orbit to the data, so by default the selected ranging sets fit one Earth orbit together ("shared by the ranging sets"); the original model's "known" is optimistic. Shared, presets I and J loosen only 1.01–1.17 times in the median relative to "known"; with a single ranging set (R1) it equals fitting each set on its own, which loosens the built-in presets about 2.2–4.3 times in the median at 50–200 AU. Real ephemerides fit Earth's orbit to more data than this App has, so the truth should lie between "shared" and "known".
- Kuiper-belt ring: the reference ephemerides fitted the Kuiper-belt ring mass (DE440: one ring at 44 AU), so the signal in the blind-spot directions may already have been absorbed. By default one ring's mass at 44 AU is fitted together with the perturber (one value shared by all data sets), so the limits do not rely on it not having been absorbed; the original model's "not fitted" holds only if it was not.
- Default vs. original model: pixel by pixel, the default median limits are about 4.2 times the original model's for R1, 2.1 for I and 1.6 for J (50 AU), and tens to hundreds of times in directions that Earth's orbit or the ring almost absorb. In injection tests at 100 AU, counting only the injected signal, the mass needed for a detection rises about 5.3 times for R1 and 1.8 times for J in the median. None of the presets is a detection. With the defaults J has log Q 2.40, above all 40 sign-flip runs but below the threshold 4.61; this is not a detection (on its source see the next item).
- Do the data sets want the same ring mass? With the ring fitted, the direction details list the ring mass each data set wants on its own and an e-value for "all data sets share one ring mass". The built-in J gets E ≈ 560 under the defaults (assuming white-noise residuals) but only about 42 when the estimated short-range residual correlation is taken into account, below 100, so no disagreement is claimed. J's log Q 2.40 drops to −0.73 with one ring mass per data set and disappears if either Mars or JPL Saturn is removed, but since the disagreement is not established its source is left open. R1 and I show no evidence of disagreement under either Earth setting (E ≤ 7.1).
- Circular prograde orbits only; nothing inside 50 AU.
- Tested on an old Android 10 tablet and desktop browsers; not yet on iOS or new phones.
- It is an inference tool: it shows what the data exclude and where they point, not a discovery claim.

### Data sources

Full citations are in the Chinese section above and in the App's last section. Please cite the original sources when publishing results based on these data: Di Ruscio et al. 2020 (A&A 640, A7; data from the INPOP team's APDB), NASA/JPL Solar System Dynamics (retrieved 2026-10-20), Konopliv et al. 2011, Hees et al. 2014, and the JPL DE440 ephemeris (Park et al. 2021). The comparison quotes Table 3 of Fienga et al. 2020 (A&A 640, A6) and uses none of its data.

### Version and feedback

Version 0.2.9; the version and code hash are shown at the bottom of the App's "How to read" section and in every JSON export. This repository is the website itself (static files only). Questions and suggestions are welcome as Issues.
