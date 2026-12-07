// 背景執行緒：持有一份引擎（節點、基底），替主畫面算天空圖的一塊、點一個方向的細節、翻號空臂、擬合優度、觀測建議。
import { Survey } from "./engine/survey.js";
import { RingSurvey } from "./engine/ring.js";
import { readout } from "./engine/survey.js";
import { candidateSpec, responses, eigOf } from "./engine/plan.js";
import { gofGuard } from "./engine/gof.js";
import { jointOf } from "./engine/nodes.js";
import { ringConsistency } from "./engine/ringcheck.js";

let sv = null;

self.onmessage = async (ev) => {
  const m = ev.data;
  try {
    if (m.type === "init") {
      const t0 = performance.now();
      const payload = await (await fetch(m.dataUrl)).json();
      sv = new Survey(payload);
      self.postMessage({ type: "ready", id: m.id, ms: performance.now() - t0 });
    } else if (m.type === "options") {
      // 物理強化 1a：地球軌道的處理改了就重建整個引擎（內建＋上傳的節點都在 payload.nodes 裡）
      // 物理強化 1b：古柏帶環一起估 → RingSurvey（Survey 的子類別，環質量全部資料共用一份）；不估 → 原本的 Survey
      const p = sv.payload;
      p.consts = { ...p.consts, EARTH_NUISANCE: !!m.earth };
      sv = m.ring ? new RingSurvey(p) : new Survey(p);
      self.postMessage({ type: "options", id: m.id });
    } else if (m.type === "joint") {
      // 物理強化 1a-2：選到兩組以上測距 → 併成一個節點（共用地球參數）；同一份 spec 已經建過就不重建。回傳引擎要用的節點清單
      const J = jointOf(sv.payload.nodes, m.ids);
      if (J) {
        const old = sv.payload.nodes[J.id];
        const same = old && sv.nodes[J.id] && old.parts.length === J.spec.parts.length && old.parts.every((q, i) => q === J.spec.parts[i]);
        if (!same) sv.addNode(J.spec);
      }
      self.postMessage({ type: "joint", id: m.id, ids: J ? J.ids : m.ids });
    } else if (m.type === "addNode") {
      const r = sv.addNode(m.spec);
      // r 自己有 id（節點名稱），要放在前面，不然會蓋掉請求編號、主畫面永遠等不到回覆（第 2 段的錯，段 2 補時在瀏覽器裡抓到）
      self.postMessage({ ...r, node: r.id, type: "added", id: m.id });
    } else if (m.type === "select") {
      const t0 = performance.now();
      const r = sv.select(m.ids);
      for (const id of m.ids) sv.basis(id);
      // 物理強化 1d：環一起估時，各組資料各自估的環質量與「共用一份」的一致性 e 值（白雜訊版；engine/ringcheck.js）
      let ringCheck = null;
      if (sv.ringMode) {
        try {
          const rc = ringConsistency(sv, m.ids);
          ringCheck = { sets: rc.sets.map((q) => ({ set: q.set, mass: q.mass, sigma: q.sigma })), logE: rc.logE, chi2: rc.chi2, df: rc.df };
        } catch (err) { ringCheck = { error: String(err && err.message || err) }; }   // 例：某一組對環完全沒有資訊（G 不是正定的）
      }
      self.postMessage({ type: "selected", id: m.id, ...r, ringCheck, ms: performance.now() - t0 });
    } else if (m.type === "chunk") {
      const t0 = performance.now();
      const rows = sv.mapChunk(m.R, m.nside, m.p0, m.p1, m.psis);
      const out = rows.map((r) => ({
        pix: r.pix, lam: r.lam, beta: r.beta,
        per: r.per.map((e) => ({ psi: e.psi, m_up: e.m_up, m_lo: e.m_lo, excludedAll: e.excludedAll, supLR: e.supLR, logE: e.logE, mHat: e.mHat,
          b: e.b, c: e.c, used: e.used, lam: e.lam, beta: e.beta, dom: e.dom, domShare: e.domShare, ring: e.ring, pn: e.pn })),
      }));
      self.postMessage({ type: "chunk", id: m.id, rows: out, ms: performance.now() - t0 });
    } else if (m.type === "readout") {
      self.postMessage({ type: "readout", id: m.id, result: readout(sv, m.rows, m.R) });
    } else if (m.type === "detail") {
      self.postMessage({ type: "detail", id: m.id, result: sv.detail(m.q) });
    } else if (m.type === "gof") {
      // 擬合優度：只扣干擾參數；有偵測時再扣讀出列出的每個候選方向的攝動體範本（質量自由），取比值最小的那個
      // （段 2 補 2：只扣主方向時，主方向常是真值的對蹠雙胞胎，真訊號會被誤報；見 engine/gof.js）。格內時間修正已在節點裡。
      const result = m.ids.map((id) => ({ id, ...gofGuard(sv.nodes[id], m.hs || []) }));
      self.postMessage({ type: "gof", id: m.id, result });
    } else if (m.type === "flip") {
      self.postMessage({ type: "flip", id: m.id, result: m.seeds.map((s) => sv.flipLogQ(s)) });
    } else if (m.type === "eig") {
      const t0 = performance.now();
      const R = responses(candidateSpec(m.cand), sv.consts, m.hyps);
      const r = eigOf(R, m.L0, m.H0, m.masses, m.truths, m.seed);
      self.postMessage({ type: "eig", id: m.id, result: { key: m.cand.key, n: R.n, basisShare: R.basisShare, eig: r.eig, se: r.se, per: r.per,
        ms: performance.now() - t0 } }, [r.per.buffer]);
    }
  } catch (err) {
    self.postMessage({ type: "error", id: m.id, message: String(err && err.stack || err) });
  }
};
