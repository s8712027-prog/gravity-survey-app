// 離線：先走網路（改版立刻生效），網路不通才用快取；第一次開啟時把整個 App 收進快取。
const CACHE = "gravity-survey-v0.2.8";
const SHELL = ["./", "./index.html", "./style.css", "./app.js", "./worker.js", "./version.js", "./manifest.webmanifest",
  "./data/nodes.json", "./icons/icon.svg", "./icons/icon-192.png", "./icons/icon-512.png", "./icons/icon-512-maskable.png",
  ...["basis", "evidence", "filter", "forward", "geometry", "gof", "kepler", "linalg", "nodes", "numeric", "plan", "ring", "ringcheck", "sky", "special", "survey", "tidal", "upload"].map((f) => `./engine/${f}.js`)];

self.addEventListener("install", (ev) => {
  ev.waitUntil(caches.open(CACHE).then((c) => c.addAll(SHELL)).then(() => self.skipWaiting()));
});
self.addEventListener("activate", (ev) => {
  ev.waitUntil(caches.keys().then((ks) => Promise.all(ks.filter((k) => k !== CACHE).map((k) => caches.delete(k)))).then(() => self.clients.claim()));
});
self.addEventListener("fetch", (ev) => {
  if (ev.request.method !== "GET") return;
  ev.respondWith(fetch(ev.request).then((res) => {
    if (res.ok && new URL(ev.request.url).origin === location.origin) {
      const copy = res.clone();
      caches.open(CACHE).then((c) => c.put(ev.request, copy));
    }
    return res;
  }).catch(() => caches.match(ev.request)));
});
