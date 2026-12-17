// Vestibüler model çekirdeği: kanal geometrisi, yerçekimi, partikül dinamiği, kupula ve nistagmus.
// Kafa koordinatı: x = ileri (burun), y = sol, z = yukarı. Dünya koordinatı oturan hastada aynı.
// Kaynaklar: Cummings Otolaryngology bl.128 (Carey & Della Santina) ilke 3–8; UpToDate BPPV.
(function (root) {
  const D2R = Math.PI / 180;

  // ---------- küçük vektör / matris yardımcıları ----------
  const v = {
    add: (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]],
    sub: (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]],
    mul: (a, s) => [a[0] * s, a[1] * s, a[2] * s],
    dot: (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2],
    cross: (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]],
    norm: (a) => { const l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; },
  };
  function mmul(A, B) { const C = [[0,0,0],[0,0,0],[0,0,0]]; for (let i=0;i<3;i++) for (let j=0;j<3;j++) for (let k=0;k<3;k++) C[i][j]+=A[i][k]*B[k][j]; return C; }
  function mvec(A, x) { return [A[0][0]*x[0]+A[0][1]*x[1]+A[0][2]*x[2], A[1][0]*x[0]+A[1][1]*x[1]+A[1][2]*x[2], A[2][0]*x[0]+A[2][1]*x[1]+A[2][2]*x[2]]; }
  function mT(A) { return [[A[0][0],A[1][0],A[2][0]],[A[0][1],A[1][1],A[2][1]],[A[0][2],A[1][2],A[2][2]]]; }
  function Rx(a) { a *= D2R; const c = Math.cos(a), s = Math.sin(a); return [[1,0,0],[0,c,-s],[0,s,c]]; }
  function Ry(a) { a *= D2R; const c = Math.cos(a), s = Math.sin(a); return [[c,0,s],[0,1,0],[-s,0,c]]; }
  function Rz(a) { a *= D2R; const c = Math.cos(a), s = Math.sin(a); return [[c,-s,0],[s,c,0],[0,0,1]]; }

  // ---------- poz -> kafa yönelimi ----------
  // tilt: gövdenin yana yatışı (Semont/Gufoni) + = sağ taraf aşağı (dünya x ekseni etrafında)
  // pitch: gövdenin arkaya yatışı, 0 oturur, 90 sırtüstü
  // roll: sırtüstü gövdenin uzun ekseni etrafında dönüşü, + = sola döner (sol taraf aşağı)
  // yaw: boyun rotasyonu, + = baş sola döner
  // neck: boyun fleksiyonu, + = çene göğse (fleksiyon), - = ekstansiyon (baş sarkıtma)
  function headMatrix(p) {
    const body = mmul(mmul(Rx(p.tilt || 0), Ry(-(p.pitch || 0))), Rz(p.roll || 0));
    const neck = mmul(Ry(p.neck || 0), Rz(p.yaw || 0));
    return mmul(body, neck); // kafa -> dünya
  }
  function gravityInHead(p) { return mvec(mT(headMatrix(p)), [0, 0, -1]); }

  // ---------- kanal geometrisi (sağ kulak; sol = ayna) ----------
  const s2 = Math.SQRT1_2, HC_TILT = 20; // HC ön ucu ~20° yukarı (Cummings Şekil 128.14)
  const RIGHT = {
    // k: partikül hareketliliği (°/s); HC'de partikül geçişi daha yavaş (HC-BPPV nistagmusu ~1 dk sürer, UpToDate)
    HC: { e1: [Math.cos(HC_TILT*D2R), 0, Math.sin(HC_TILT*D2R)], e2: [0, -1, 0], th0: -40, th1: 250, rest: 165, c: [0.05, -0.95, 0.1], polarity: 'petal', k: 3.5 },
    PC: { e1: [-s2, -s2, 0], e2: [0, 0, 1], th0: -110, th1: 160, c: [-0.55, -0.55, 0.55], polarity: 'fugal', k: 16 },
    // AC ampullası önde, kanal başın tepesinden geçip arkada ortak krusla utrikülüse iner; partiküller ampuller kolda durur
    AC: { e1: [s2, -s2, 0], e2: [0, 0, 1], th0: -15, th1: 200, rest: -11, c: [0.45, -0.45, 0.95], polarity: 'fugal', k: 16 },
  };
  const mirror = (a) => [a[0], -a[1], a[2]];
  function canal(side, name) {
    const r = RIGHT[name];
    const g = side === 'R' ? r : { ...r, e1: mirror(r.e1), e2: mirror(r.e2), c: mirror(r.c) };
    const n = v.cross(g.e1, g.e2); // θ artışının sağ el ekseni
    const sigma = g.polarity === 'petal' ? 1 : -1; // ilke 4 ile türetilir (testte doğrulanır)
    return { side, name, ...g, n, omega: v.mul(n, sigma) };
  }
  const tangent = (C, th) => { th *= D2R; return v.add(v.mul(C.e1, -Math.sin(th)), v.mul(C.e2, Math.cos(th))); };
  const point = (C, th, r = 1) => { th *= D2R; return v.add(C.c, v.add(v.mul(C.e1, r*Math.cos(th)), v.mul(C.e2, r*Math.sin(th)))); };

  // ---------- simülasyon ----------
  const P = {
    kRef: 16,     // °/s referans hareketlilik (akış kazancı buna göre normalize edilir)
    tauV: 1.8,    // s, partikül hızlanma gecikmesi (latansın bir kısmı)
    stick: 0.06,  // statik eşik: bundan küçük tanjansiyel g partikülü kımıldatmaz
    latMin: 3.0, latMax: 5.0, // s, duran partikülün harekete başlama gecikmesi (klinik latans 1–5 sn)
    tauCup: 4.0,  // s, kupula geri dönüş zaman sabiti
    gFlow: 0.06,  // akış -> kupula kazancı
    gLoad: 0.9,   // kupulaya yaslanan / yapışık partikül yükü kazancı
    ewald2: 0.4,  // inhibitör yanıtın uyarıcıya oranı
    fatDist: 500, // ° ortalama partikül yolu başına kümenin dağılması (yorulma)
    fatRecover: 300, // s, dinlenmeyle yorulmanın düzelmesi
    detachRate: 200, // °/s, bu hızın üstündeki ani pozisyon değişikliği kupuladaki debrisi koparır
  };

  function createState(cond) {
    // cond: {side:'R'|'L', canal:'PC'|'HC'|'AC', type:'canalo'|'cupulo', arm?:'long'|'short'}
    if (cond.canal === 'CENTRAL') return { cond, C: null, parts: [], cup: 0, fat: 1, t: 0 };
    const C = canal(cond.side, cond.canal);
    const parts = [];
    const n = 14;
    for (let i = 0; i < n; i++) {
      let th;
      if (cond.type === 'cupulo') th = C.th0;
      else if (cond.canal === 'HC') th = C.rest + (i - n / 2) * 0.9;
      else if (cond.canal === 'AC') th = C.rest + (i - n / 2) * 0.05;
      else th = restAngle(C, [0, 0, -1]) + (i - n / 2) * 0.08;
      const lat = P.latMin + (P.latMax - P.latMin) * ((i * 7919) % n) / n;
      parts.push({ th, vel: 0, out: false, stuck: cond.type === 'cupulo', lat, wait: 0 });
    }
    return { cond, C, parts, cup: 0, fat: 1, t: 0 };
  }
  function restAngle(C, g) { // yay üzerinde en alçak nokta (sınırlar içinde)
    let best = C.th0, bv = Infinity;
    for (let th = C.th0; th <= C.th1; th += 0.5) { const val = -v.dot(point(C, th), g); if (val < bv) { bv = val; best = th; } }
    return best;
  }

  // dt saniye ilerlet; pose = mevcut baş pozisyonu
  function step(S, pose, dt) {
    const g = gravityInHead(pose);
    const gRate = S.gPrev ? Math.acos(Math.max(-1, Math.min(1, v.dot(g, S.gPrev)))) / D2R / dt : 0;
    S.gPrev = g;
    if (S.cond.canal === 'CENTRAL') return centralStep(S, g, dt);
    const C = S.C;
    let flow = 0, load = 0, inCanal = 0, moved = 0;
    for (const p of S.parts) {
      if (p.out) continue;
      inCanal++;
      const gt = v.dot(g, tangent(C, p.th));
      if (p.stuck) { // kupulolitiazis: kupulaya yapışık; ani hızlı baş hareketiyle kopabilir (Gufoni/Casani mantığı)
        if (gRate > P.detachRate) { p.stuck = false; p.th = C.th0 + 2; p.wait = p.lat; } else { load += gt; continue; }
      }
      let target = Math.abs(gt) < P.stick ? 0 : C.k * gt;
      if (Math.abs(p.vel) < 0.5) { // duran partikül: yapışma -> latans
        if (target !== 0) { p.wait += dt; if (p.wait < p.lat) target = 0; } else p.wait = 0;
      } else p.wait = p.lat;
      p.vel += (target - p.vel) * Math.min(1, dt / P.tauV);
      let nth = p.th + p.vel * dt;
      if (nth <= C.th0) { nth = C.th0; p.vel = 0; } // ampulla ucunda durur (kanalolitiazis kupulaya yapışmaz)
      if (nth >= C.th1) { p.out = true; p.vel = 0; continue; }               // utrikülüse çıktı
      flow += (nth - p.th) / dt;
      moved += Math.abs(nth - p.th);
      p.th = nth;
    }
    // yorulma: hareket eden küme dağılır, dinlenince toparlanır
    S.fat += (-(moved / Math.max(1, inCanal)) / P.fatDist * S.fat + (1 - S.fat) * dt / P.fatRecover);
    S.fat = Math.max(0.3, Math.min(1, S.fat));
    const n = S.parts.length;
    // kupula: akışla sürülen bileşen (zamanla söner) + statik yük
    S.cup += (P.gFlow * (P.kRef / C.k) * flow / n * S.fat - S.cup / P.tauCup) * dt;
    const loadTerm = P.gLoad * load / n;
    const c = S.cup + loadTerm; // + = ampullofugal sapma
    let e = C.polarity === 'fugal' ? c : -c; // + = uyarı
    if (e < 0) e *= P.ewald2;
    const w = v.mul(C.omega, e);
    S.t += dt;
    return { e, cupula: c, inCanal, nyst: decompose(w), g };
  }

  // Santral pozisyonel nistagmus (karşılaştırma için, fizik değil klinik tanım; UpToDate BPPV ayırıcı tanı):
  // sırtüstü/baş sarkık pozisyonda latanssız başlayan, pozisyon korundukça süren, yorulmayan, torsiyonsuz aşağı vuran nistagmus.
  function centralStep(S, g, dt) {
    const supine = Math.max(0, -g[0]) + Math.max(0, g[2]) * 0.6; // sırtüstü + baş sarkıklığı
    const V = -1.1 * Math.min(1.2, supine);
    S.t += dt;
    return { e: 0, cupula: 0, inCanal: 0, nyst: { H: 0, V, T: 0, mag: Math.abs(V) }, g };
  }

  // hızlı faz dönüş vektörünü klinik bileşenlere ayır
  // H > 0: hastanın SAĞINA vuran; V > 0: yukarı vuran; T > 0: üst kutup hastanın SAĞ kulağına
  function decompose(w) { return { H: -w[2], V: -w[1], T: w[0], mag: Math.hypot(w[0], w[1], w[2]) }; }

  // Test ve manevra tanımları: [poz, geçiş süresi (s), bekleme (s), etiket]
  const SIT = { tilt: 0, pitch: 0, roll: 0, yaw: 0, neck: 0 };
  const sideSign = (s) => (s === 'R' ? -1 : 1); // sağa çevirme = negatif yaw
  const PROTOCOLS = {
    dixHallpike: (s) => [
      [{ ...SIT }, 0.1, 2, 'Oturur, karşıya bakıyor'],
      [{ ...SIT, yaw: 45 * sideSign(s) }, 1.2, 1.5, `Baş ${s === 'R' ? 'sağa' : 'sola'} 45°`],
      [{ ...SIT, pitch: 90, neck: -20, yaw: 45 * sideSign(s) }, 1.5, 40, `Hızla sırtüstü, baş 20° sarkık (${s === 'R' ? 'sağ' : 'sol'} kulak aşağı)`],
      [{ ...SIT, yaw: 45 * sideSign(s) }, 1.5, 30, 'Oturur pozisyona dönüş'],
    ],
    supineRoll: () => [
      [{ ...SIT, pitch: 90, neck: 30 }, 2, 10, 'Sırtüstü, baş 30° fleksiyonda (HC dikey)'],
      [{ ...SIT, pitch: 90, neck: 30, yaw: -90 }, 1, 30, 'Baş sağa 90° (sağ kulak aşağı)'],
      [{ ...SIT, pitch: 90, neck: 30 }, 1, 30, 'Baş ortaya'],
      [{ ...SIT, pitch: 90, neck: 30, yaw: 90 }, 1, 30, 'Baş sola 90° (sol kulak aşağı)'],
      [{ ...SIT, pitch: 90, neck: 30 }, 1, 15, 'Baş ortaya'],
    ],
    bowLean: () => [
      [{ ...SIT }, 0.1, 3, 'Oturur'],
      [{ ...SIT, neck: 90 }, 1.5, 30, 'Öne eğilme (bow), baş 90° fleksiyon'],
      [{ ...SIT }, 1.5, 15, 'Dik'],
      [{ ...SIT, neck: -45 }, 1.5, 30, 'Geriye yaslanma (lean), baş 45° ekstansiyon'],
      [{ ...SIT }, 1.5, 10, 'Dik'],
    ],
    epley: (s) => { const y = sideSign(s); return [
      [{ ...SIT }, 0.1, 2, 'Oturur'],
      [{ ...SIT, yaw: 45 * y }, 1.2, 1, `Baş ${s === 'R' ? 'sağa' : 'sola'} 45°`],
      [{ ...SIT, pitch: 90, neck: -20, yaw: 45 * y }, 1.5, 45, '1. Dix-Hallpike pozisyonu'],
      [{ ...SIT, pitch: 90, neck: -20, yaw: -45 * y }, 2, 45, '2. Baş karşı tarafa 90° çevrilir'],
      [{ ...SIT, pitch: 90, neck: -10, roll: -90 * y, yaw: -45 * y }, 2, 45, '3. Gövde yana, burun yere 45°'],
      [{ ...SIT, yaw: -45 * y, neck: 20 }, 2, 20, '4. Oturur, çene hafif aşağı'],
    ]; },
    semont: (s) => { const y = sideSign(s), t = s === 'R' ? 1 : -1; return [
      [{ ...SIT }, 0.1, 2, 'Oturur'],
      [{ ...SIT, yaw: -45 * y }, 1.2, 1, `Baş sağlam tarafa 45°`],
      [{ ...SIT, tilt: 90 * t, yaw: -45 * y }, 1.2, 60, '1. Hızla etkilenen tarafa yatırılır (oksiput yatakta)'],
      [{ ...SIT, tilt: -105 * t, yaw: -45 * y }, 1.2, 60, '2. Hızla karşı tarafa savrulur, burun yere (modelde 195°)'],
      [{ ...SIT }, 2, 20, '3. Oturur'],
    ]; },
    lempert: (s) => { const y = sideSign(s); return [
      [{ ...SIT, pitch: 90, neck: 30 }, 2, 5, 'Sırtüstü, baş 30° fleksiyon'],
      [{ ...SIT, pitch: 90, neck: 30, yaw: 90 * y }, 1, 30, '1. Baş etkilenen tarafa 90°'],
      [{ ...SIT, pitch: 90, neck: 30 }, 1, 30, '2. Baş ortaya (sağlam tarafa 90°)'],
      [{ ...SIT, pitch: 90, neck: 30, yaw: -90 * y }, 1, 30, '3. Baş sağlam tarafa 90°'],
      [{ ...SIT, pitch: 90, neck: 30, roll: -90 * y, yaw: -90 * y }, 1.5, 30, '4. Yüzüstü (180°)'],
      [{ ...SIT, pitch: 90, neck: 30, roll: -180 * y, yaw: -90 * y }, 1.5, 30, '5. Etkilenen kulak yukarıda kalacak şekilde 270°'],
      [{ ...SIT }, 2.5, 10, '6. Oturur'],
    ]; },
    gufoniGeo: (s) => { const t = s === 'R' ? -1 : 1; return [ // sağlam tarafa yatış, burun yere
      [{ ...SIT }, 0.1, 2, 'Oturur'],
      [{ ...SIT, tilt: 90 * t }, 1, 60, '1. Hızla sağlam tarafa yatış'],
      [{ ...SIT, tilt: 90 * t, yaw: 45 * (s === 'R' ? 1 : -1) }, 1, 120, '2. Burun yere 45° çevrilir'],
      [{ ...SIT }, 2, 10, '3. Oturur'],
    ]; },
    gufoniApo: (s) => { const t = s === 'R' ? 1 : -1; return [ // etkilenen tarafa yatış, burun yukarı
      [{ ...SIT }, 0.1, 2, 'Oturur'],
      [{ ...SIT, tilt: 90 * t }, 0.45, 60, '1. Hızla etkilenen tarafa yatış (ani durma debrisi kupuladan koparabilir)'],
      [{ ...SIT, tilt: 90 * t, yaw: 45 * (s === 'R' ? 1 : -1) }, 0.5, 120, '2. Baş hızla 45° yukarı (burun tavana)'],
      [{ ...SIT }, 2, 10, '3. Oturur'],
    ]; },
    vannucchi: (s) => { const t = s === 'R' ? -1 : 1; return [ // sağlam tarafa uzun süreli zorunlu yatış
      [{ ...SIT }, 0.1, 2, 'Oturur'],
      [{ ...SIT, tilt: 90 * t }, 2, 240, 'Sağlam kulak aşağıda yatar (önerilen süre 12 saat; simülasyonda 4 dakikaya kısaltıldı)'],
      [{ ...SIT }, 2, 10, 'Oturur'],
    ]; },
    centralHang: () => [
      [{ ...SIT }, 0.1, 3, 'Oturur'],
      [{ ...SIT, pitch: 90, neck: -25 }, 1.5, 40, 'Düz baş sarkıtma'],
      [{ ...SIT }, 1.5, 15, 'Oturur'],
    ],
    yacovino: () => [ // Yacovino 2009: baş 30° sarkık → sırtüstü baş 30° öne → oturur baş 30° öne
      [{ ...SIT }, 0.1, 2, 'Oturur'],
      [{ ...SIT, pitch: 90, neck: -30 }, 1.5, 30, '1. Sırtüstü, baş 30° sarkık (düz, çevirmeden)'],
      [{ ...SIT, pitch: 90, neck: 30 }, 1.5, 30, '2. Sırtüstü kalırken baş 30° öne (çene göğse)'],
      [{ ...SIT, neck: 30 }, 2, 20, '3. Oturur, baş 30° önde'],
    ],
  };

  // pozlar arasında doğrusal enterpolasyon (açılar küçük adımlarla; görselde de aynı kullanılır)
  function lerpPose(a, b, u) { const o = {}; for (const k of ['tilt','pitch','roll','yaw','neck']) o[k] = (a[k]||0) + ((b[k]||0) - (a[k]||0)) * u; return o; }
  function timeline(steps) { // her adım için başlangıç zamanı
    let t = 0; const out = [];
    let prev = steps[0][0];
    for (const [pose, trans, hold, label] of steps) { out.push({ from: prev, pose, t0: t, trans, hold, label }); t += trans + hold; prev = pose; }
    return { segs: out, total: t };
  }
  function poseAt(tl, t) {
    for (let i = tl.segs.length - 1; i >= 0; i--) { const s = tl.segs[i]; if (t >= s.t0) { const u = Math.min(1, (t - s.t0) / s.trans); const e = u < 0.5 ? 2*u*u : 1 - Math.pow(-2*u+2,2)/2; return { pose: lerpPose(s.from, s.pose, e), seg: i }; } }
    return { pose: tl.segs[0].pose, seg: 0 };
  }

  // tüm protokolü koştur, zaman serisi döndür
  function run(cond, steps, dt = 0.02, state) {
    const S = state || createState(cond);
    const tl = timeline(steps);
    const series = [];
    for (let t = 0; t <= tl.total; t += dt) { const { pose, seg } = poseAt(tl, t); const r = step(S, pose, dt); series.push({ t, seg, ...r }); }
    return { S, tl, series };
  }

  const api = { D2R, v, headMatrix, gravityInHead, canal, tangent, point, P, createState, restAngle, step, decompose, PROTOCOLS, timeline, poseAt, lerpPose, run, Rx, Ry, Rz, mvec, mmul };
  if (typeof module !== 'undefined') module.exports = api; else root.Vestib = api;
})(typeof window !== 'undefined' ? window : globalThis);
