// Bump on every release. Pages are network-first, so fixes reach returning visitors.
const CACHE_NAME = 'genome-dashboard-v3';
const ASSETS = [
  './',
  './index.html',
  './modules/index.mjs',
  './modules/dna-utils.mjs',
  './modules/pgx-engine.mjs',
  './modules/ancestry-haplo.mjs',
  './modules/prs-engine.mjs',
  './modules/composite-panels.mjs',
  './modules/compare-engine.mjs',
  './modules/llm-distiller.mjs',
  './modules/ui-extensions.mjs',
  'https://cdn.jsdelivr.net/npm/chart.js@4.4.1/dist/chart.umd.min.js',
  'https://fonts.googleapis.com/css2?family=Inter:wght@300;400;500;600;700;800;900&family=JetBrains+Mono:wght@400;500&display=swap'
];

self.addEventListener('install', e => {
  e.waitUntil(caches.open(CACHE_NAME).then(cache => cache.addAll(ASSETS.map(url => new Request(url, { cache: 'reload' })))));
  self.skipWaiting();
});

self.addEventListener('activate', e => {
  e.waitUntil(caches.keys().then(keys =>
    Promise.all(keys.filter(k => k !== CACHE_NAME).map(k => caches.delete(k)))
  ));
  self.clients.claim();
});

const fetchAndCache = request => fetch(request).then(resp => {
  if (resp.ok && request.method === 'GET' && request.url.startsWith('http')) {
    const clone = resp.clone();
    caches.open(CACHE_NAME).then(cache => cache.put(request, clone));
  }
  return resp;
});

self.addEventListener('fetch', e => {
  if (e.request.mode === 'navigate') {
    e.respondWith(fetchAndCache(e.request).catch(() => caches.match('./index.html')));
  } else {
    e.respondWith(caches.match(e.request).then(cached => cached || fetchAndCache(e.request)));
  }
});
