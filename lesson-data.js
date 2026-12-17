// Ders verisi: her hastalık durumu → tanı testleri, beklenen nistagmus, tedavi manevraları.
// Simülatör menüleri, algoritma ağacı yaprakları ve test-model.js aynı tablodan beslenir.
// İşaretler: H + = hastanın sağına vuran, V + = yukarı vuran, T + = üst kutup hastanın sağ kulağına vuran.
(function (root) {
  const SIDE = { R: { ad: 'sağ', Ad: 'Sağ', karsi: 'sol', K: 'L' }, L: { ad: 'sol', Ad: 'Sol', karsi: 'sağ', K: 'R' } };

  // Sağ taraf için yazılır; sol taraf ayna ile üretilir (H ve T işaret değiştirir, protokol tarafı değişir).
  // abs: protokol tarafa bağlı değilse (supine roll hep önce sağa çevirir) yön aynalanmaz.
  const BASE = [
    {
      key: 'PC', grup: 'Posterior kanal BPPV',
      label: (s) => `${SIDE[s].Ad} posterior kanal – kanalolitiazis`,
      cond: (s) => ({ side: s, canal: 'PC', type: 'canalo' }),
      tests: (s) => [
        { p: 'dixHallpike', a: s, label: `Dix-Hallpike – ${SIDE[s].ad} (tanısal)`,
          checks: [{ seg: 2, V: 1, T: 1 }, { seg: 3, V: -1, T: -1 }],
          expect: `Birkaç saniye latanstan sonra yukarı vuran + torsiyonel nistagmus; üst kutup alttaki (${SIDE[s].ad}) kulağa vurur. <60 sn sürer. Oturunca ters yönde, daha zayıf tekrarlar; tekrarlandıkça yorulur.` },
        { p: 'dixHallpike', a: SIDE[s].K, label: `Dix-Hallpike – ${SIDE[s].karsi} (karşı taraf)`, weakerThan: 0,
          expect: 'Etkilenen kanal bu pozisyonda az hareket eder: yanıt zayıf ya da yok.' },
      ],
      treat: (s) => [
        { p: 'epley', a: s, label: `Epley – ${SIDE[s].ad}`, clears: true, ev: 'Tek seans başarı ~%85; Epley ve Semont eşdeğer (UpToDate; AAO-HNS 2017).' },
        { p: 'semont', a: s, label: `Semont – ${SIDE[s].ad}`, clears: true, ev: 'Epley ile eşdeğer etkinlik (UpToDate).' },
        { p: 'epley', a: SIDE[s].K, label: `Epley – yanlış taraf (${SIDE[s].karsi})`, clears: false, ev: 'Taraf tayini yanlışsa manevra partikülü atmaz.' },
      ],
    },
    {
      key: 'HCgeo', grup: 'Horizontal (lateral) kanal BPPV',
      label: (s) => `${SIDE[s].Ad} horizontal kanal – geotropik (kanalolitiazis)`,
      cond: (s) => ({ side: s, canal: 'HC', type: 'canalo', arm: 'long' }),
      tests: (s) => [
        { p: 'supineRoll', a: null, label: 'Supine roll testi',
          checks: [{ seg: 1, H: 1, abs: 1 }, { seg: 3, H: -1, abs: 1 }, { stronger: s === 'R' ? [1, 3] : [3, 1] }],
          expect: `Her iki yana çevirmede de yere doğru (geotropik) horizontal nistagmus; ${SIDE[s].ad} kulak aşağıdayken daha güçlü → taraf ${SIDE[s].ad}. Yorulma azdır, nistagmus uzun sürebilir.` },
        { p: 'bowLean', a: null, label: 'Bow-and-lean testi',
          checks: [{ seg: 1, H: 1 }, { seg: 3, H: -1 }],
          expect: `Öne eğilmede (bow) ${SIDE[s].ad}a, geriye yaslanmada (lean) ${SIDE[s].karsi}a vuran nistagmus: geotropik formda bow yönü etkilenen tarafı gösterir.` },
      ],
      treat: (s) => [
        { p: 'lempert', a: s, label: `Lempert (barbekü 360°) – ${SIDE[s].ad}`, clears: true, ev: 'Etkilenen kulaktan sağlam kulağa adım adım 360°; 2–4 kez ya da nistagmus kaybolana kadar (UpToDate).' },
        { p: 'gufoniGeo', a: s, label: `Gufoni (geotropik) – ${SIDE[s].ad}`, clears: true, ev: 'Sağlam kulak üzerine hızla yatış, baş hızla yüz yere, 2 dk. Çift kör RKÇ: 24 saatte %83.8 vs sham ~%10 (Mandalà 2013).' },
        { p: 'vannucchi', a: s, label: `Vannucchi zorunlu yan yatış – ${SIDE[s].ad}`, clears: true, ev: 'Sağlam kulak aşağı 12 saat; 1 saatlik kısa form ~%70 düzelme (UpToDate). Manevrayı tolere edemeyenlerde.' },
      ],
    },
    {
      key: 'HCapo', grup: 'Horizontal (lateral) kanal BPPV',
      label: (s) => `${SIDE[s].Ad} horizontal kanal – apojeotropik (kupulolitiazis)`,
      cond: (s) => ({ side: s, canal: 'HC', type: 'cupulo' }),
      tests: (s) => [
        { p: 'supineRoll', a: null, label: 'Supine roll testi',
          checks: [{ seg: 1, H: -1, abs: 1 }, { seg: 3, H: 1, abs: 1 }, { stronger: s === 'R' ? [3, 1] : [1, 3] }],
          expect: `Her iki yana çevirmede de yukarıdaki kulağa (apojeotropik) vuran, pozisyon korundukça süren nistagmus; ${SIDE[s].karsi} (sağlam) kulak aşağıdayken daha güçlü → taraf ${SIDE[s].ad}.` },
      ],
      treat: (s) => [
        { p: 'gufoniApo', a: s, label: `Gufoni (apojeotropik) – ${SIDE[s].ad}`, detaches: true,
          then: { test: 'supineRoll', checks: [{ seg: 1, H: 1, abs: 1 }, { seg: 3, H: -1, abs: 1 }], treat: 'gufoniGeo' },
          ev: 'Etkilenen tarafa yatış, baş hızla yüz yukarı. Kim 2012 RKÇ: ilk gün %73 (baş sallama %62, sham %35); Mandalà 2013 çift kör RKÇ apojeotropik formu da kapsıyor.' },
        { p: 'gufoniGeo', a: s, label: `Gufoni (geotropik) – ${SIDE[s].ad}, dönüşümden sonra`,
          ev: 'Apojeotropik Gufoni ve geotropik supine roll\'dan sonra "Durumu koruyarak çalıştır" ile kullanın. Sıfırdan çalıştırılırsa debris kupulada kaldığı için temizlemez.' },
      ],
    },
    {
      key: 'AC', grup: 'Anterior kanal BPPV (nadir, %1–2)',
      label: (s) => `${SIDE[s].Ad} anterior kanal – kanalolitiazis`,
      cond: (s) => ({ side: s, canal: 'AC', type: 'canalo' }),
      tests: (s) => [
        { p: 'dixHallpike', a: SIDE[s].K, label: `Dix-Hallpike – ${SIDE[s].karsi} (karşı taraf)`,
          checks: [{ seg: 2, V: -1, T: 1 }],
          expect: `Aşağı vuran + torsiyonel nistagmus; üst kutup etkilenen (${SIDE[s].ad}, yukarıdaki) kulağa vurur. Karşı taraf Dix-Hallpike'ta daha belirgin. Santral pozisyonel nistagmustan ayrımı: torsiyon, latans, kısa süre, yorulma.` },
        { p: 'dixHallpike', a: s, label: `Dix-Hallpike – ${SIDE[s].ad} (aynı taraf)`, weakerThan: 0,
          expect: 'Aynı yönde ama daha zayıf; anterior kanal her iki Dix-Hallpike\'ta da uyarılabilir.' },
      ],
      treat: (s) => [
        { p: 'yacovino', a: null, label: 'Yacovino (taraf gerektirmez)', clears: true, ev: 'Baş 30° sarkık → sırtüstü baş 30° öne → oturur baş 30° öne. 13 hastalık retrospektif seri (Yacovino 2009). En iyi manevra belirsiz; reverse Epley 4 hastanın 2\'sinde başarılı (UpToDate).' },
      ],
    },
  ];

  const flip = (c) => { const o = { ...c }; if (o.H) o.H = -o.H; if (o.T) o.T = -o.T; return o; };
  const CONDITIONS = [];
  for (const b of BASE) for (const s of ['R', 'L']) {
    const mir = (arr) => arr.map((t) => ({ ...t, checks: t.checks && t.checks.map((c) => (s === 'L' && !c.stronger && !c.abs ? flip(c) : c)),
      then: t.then && { ...t.then, checks: t.then.checks.map((c) => (s === 'L' && !c.abs ? flip(c) : c)) } }));
    CONDITIONS.push({ id: `${b.key}-${s}`, key: b.key, side: s, grup: b.grup, label: b.label(s), cond: b.cond(s), tests: mir(b.tests(s)), treat: mir(b.treat(s)) });
  }
  CONDITIONS.push({
    id: 'CEN', key: 'CEN', side: null, grup: 'Karşılaştırma', scripted: true,
    label: 'Santral pozisyonel nistagmus (karşılaştırma)', cond: { side: 'R', canal: 'CENTRAL' },
    tests: [
      { p: 'centralHang', a: null, label: 'Düz baş sarkıtma', checks: [{ seg: 1, V: -1, T: 0 }],
        expect: 'Latanssız başlar, pozisyon korundukça sürer, yorulmaz, torsiyonsuz saf aşağı vuran; vertigo hafif olabilir. Serebellum/beyin sapı lezyonunu düşündürür → nörolojik muayene ve MRI.' },
      { p: 'dixHallpike', a: 'R', label: 'Dix-Hallpike – sağ', checks: [{ seg: 2, V: -1, T: 0 }],
        expect: 'Tarafa bakmaksızın aynı saf aşağı vuran, kalıcı nistagmus.' },
    ],
    treat: [],
  });

  root.LessonData = { CONDITIONS, SIDE };
  if (typeof module !== 'undefined') module.exports = root.LessonData;
})(typeof window !== 'undefined' ? window : globalThis);
