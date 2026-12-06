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
2. **範圍**：選距離（50、100、200、400、800 AU，或自訂 50–1000 AU），再選天球格（768 個方向，或先 768 再細算 3,072 個方向），以及地球軌道怎麼處理：「視為已知」「測距資料共用一份」或「每組測距資料各自估」，古柏帶環「不估」或「一起估環質量」（見「限制」）。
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
- 預先登記的合成測試（先凍結判準再跑）：8/8 通過。
- 例：組合 J、100 AU、3,072 個方向，99% 上限是 0.0078–0.077 地球質量（依方向不同）。
- 速度：在很舊的 Android 10 平板上，768 個方向 10–16 秒，3,072 個方向 38–64 秒。

## 限制

- **只有一組資料時，方向幾乎定不出來。** 只用一組土星測距的測試裡，主方向可偏約 120°；App 會標示。
- **盲區**：有些方向上，點質量的訊號和古柏帶的一圈環幾乎一樣，分不開。
- **地球軌道的假設影響很大。** 測距量的是地球到目標天體的距離。預設「視為已知」假設地球軌道已由別的資料定好。「每組測距資料各自估」讓每組資料自己重新擬合地球軌道，上限會鬆很多（內建三個組合在 50–200 AU：中位數 2.2–4.3 倍，個別方向到約 40 倍）。「測距資料共用一份」讓選到的測距資料一起擬合同一份地球軌道：組合 I、J 的中位數只鬆 1.01–1.17 倍，少數資料幾乎看不到訊號的方向仍到約 45 倍；只有一組測距時（R1）和各自估相同。真實星曆擬合地球軌道用的資料比這裡多，真實情況應該在「共用」和「視為已知」之間。
- **古柏帶環**：參考星曆擬合過古柏帶環，盲區方向的訊號可能已經被吸收。預設「不估」時，上限只在這件事沒發生的前提下成立。選「一起估環質量」時，一個環的質量和攝動體一起估（全部資料共用一份），上限不再靠這個前提，但會變鬆：50 AU、地球軌道視為已知時，中位數 R1 約 3.5 倍、I 約 1.02 倍、J 約 1.15 倍，幾乎被環吸收的方向 20–40 倍，更遠處少數方向超過 200 倍；地球軌道也共用一份時，I 約 1.8 倍、J 約 1.01 倍。三個組合都沒有因此變成偵測。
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

## 版本與回報

- 目前版本 0.2.5。版本號與程式雜湊顯示在 App「怎麼讀」那一節底部，匯出的 JSON 裡也有。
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
2. **Range**: 50, 100, 200, 400, 800 AU or any distance from 50 to 1000 AU; 768 or 3,072 sky directions; Earth's orbit known, shared by the ranging sets, or fitted by each ranging set; a Kuiper-belt ring not fitted, or its mass fitted together (see Limitations).
3. **Compute**: sky map with three layers (99% mass limit, deciding data set, blind spot).
4. **Tap the map**: the limit versus distance in that direction and which data set decides it.
5. **Readout and export**: detection status, direction, credible circles and trust labels; CSV, JSON (with code and data hashes, so results can be recomputed) and PNG.

### Built-in data

Saturn Cassini normal points from the INPOP team (ranging, 2006–2017); Pluto photographic astrometry (1914–1995); Mars MRO + Odyssey ranging (2002–2013); Saturn Cassini ranging from JPL (2004–2014). Ranging is binned monthly, astrometry quarterly.

### Upload format

CSV or TSV with a header row, one observation per row. Time as decimal year, JD, MJD or ISO date. Ranging: one residual column (one-way range, m or km). Astrometry: two columns in arcsec (RA·cosδ and Dec, or ecliptic longitude·cosβ and latitude) or km. Optional error, group and station columns. Targets: Mars, Jupiter, Saturn, Pluto. By default the errors are re-estimated from the scatter, which is safe but also absorbs a strong smooth signal; if your errors already include systematics, tick "Use my error column" and the App checks the goodness of fit.

### Checked

The built-in computation was compared item by item with the original research model; pre-registered synthetic tests (criteria frozen before the run) passed 8/8. Example: preset J at 100 AU gives 99% limits of 0.0078–0.077 Earth masses depending on direction. On a very old Android 10 tablet, 768 directions take 10–16 s and 3,072 directions 38–64 s.

### Limitations

- One data set alone barely constrains the direction (about 120° off in a single-Saturn test); the App flags this.
- In some directions a point mass looks almost the same as a Kuiper-belt ring and the two cannot be told apart.
- The Earth-orbit assumption matters a lot. Ranging measures the Earth–target distance. The default treats Earth's orbit as known from other data. With "fitted by each ranging set" every ranging set re-fits Earth's orbit on its own and the limits loosen considerably (built-in presets at 50–200 AU: 2.2–4.3 times in the median, up to about 40 times in some directions). With "shared by the ranging sets" the selected ranging sets fit one Earth orbit together: presets I and J loosen only 1.01–1.17 times in the median, still up to about 45 times in a few directions where the data see almost no signal; with a single ranging set (R1) it equals the per-set fit. Real ephemerides fit Earth's orbit to more data than this App has, so the truth should lie between "shared" and "known".
- Kuiper-belt ring: the reference ephemerides fitted a Kuiper-belt ring, which may already have absorbed the signal in the blind-spot directions. With the default "not fitted", the limits hold only if that did not happen. With "fit the ring mass together", one ring's mass is fitted together with the perturber (one value shared by all data sets), so the limits no longer rely on that premise but loosen: at 50 AU with Earth's orbit known, about 3.5 times for R1, 1.02 for I and 1.15 for J in the median, 20–40 times in directions the ring almost absorbs and more than 200 times in a few directions farther out; with Earth's orbit also shared, about 1.8 times for I and 1.01 for J. None of the presets becomes a detection.
- Circular prograde orbits only; nothing inside 50 AU.
- Tested on an old Android 10 tablet and desktop browsers; not yet on iOS or new phones.
- It is an inference tool: it shows what the data exclude and where they point, not a discovery claim.

### Data sources

Full citations are in the Chinese section above and in the App's last section. Please cite the original sources when publishing results based on these data: Di Ruscio et al. 2020 (A&A 640, A7; data from the INPOP team's APDB), NASA/JPL Solar System Dynamics (retrieved 2026-10-20), Konopliv et al. 2011, Hees et al. 2014, and the JPL DE440 ephemeris (Park et al. 2021).

### Version and feedback

Version 0.2.5; the version and code hash are shown at the bottom of the App's "How to read" section and in every JSON export. This repository is the website itself (static files only). Questions and suggestions are welcome as Issues.
