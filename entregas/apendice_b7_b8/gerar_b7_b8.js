const fs = require('fs');
const { Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, AlignmentType, BorderStyle,
        VerticalAlign, ImageRun, PageBreak } = require('docx');
const d = JSON.parse(fs.readFileSync('apendice_b7_b8.json'));
const FONT = 'Times New Roman', cm = c => Math.round(c * 567);
const v = (x, n) => x.toFixed(n).replace('.', ',').replace('-', '−');
const R = (t, o = {}) => new TextRun({ text: t, font: FONT, size: o.size || 24, bold: o.bold, italics: o.italics,
                                       subScript: o.sub, superScript: o.sup });
const par = (kids, o = {}) => new Paragraph({ children: kids, alignment: o.align || AlignmentType.JUSTIFIED,
  spacing: { line: o.line || 360, before: o.before || 0, after: o.after ?? 0 }, keepNext: o.keepNext,
  indent: o.indent ? { firstLine: cm(1.25) } : undefined });
const legenda = (num, texto) => par([R(num, { bold: true, size: 20 }), R(' – ' + texto, { size: 20 })],
  { align: AlignmentType.CENTER, line: 240, before: 120, after: 60, keepNext: true });
const fonte = () => par([R('Fonte: Elaborado pelos autores (2026)', { size: 20, italics: true })],
  { align: AlignmentType.CENTER, line: 240, before: 60, after: 200 });
const secao = t => par([R(t, { bold: true })], { align: AlignmentType.LEFT, before: 240, after: 120, keepNext: true });
const img = (f, w) => { const buf = fs.readFileSync(f); const W = buf.readUInt32BE(16), H = buf.readUInt32BE(20);
  return new Paragraph({ alignment: AlignmentType.CENTER, keepNext: true, spacing: { before: 120, after: 0 },
    children: [new ImageRun({ type: 'png', data: buf, transformation: { width: w, height: Math.round(w * H / W) } })] }); };

const b = { style: BorderStyle.SINGLE, size: 6, color: '000000' }, n = { style: BorderStyle.NONE, size: 0, color: 'FFFFFF' };
function tabela(cab, linhas, larg, separaPares) {
  const cel = (c, i, tipo, k) => new TableCell({ width: { size: larg[i], type: WidthType.DXA }, verticalAlign: VerticalAlign.CENTER,
    margins: { top: 30, bottom: 30, left: 50, right: 50 },
    borders: { top: tipo === 'h' ? b : n, left: n, right: n,
               bottom: (tipo === 'h' || k === linhas.length - 1) ? b : n },
    children: [new Paragraph({ alignment: AlignmentType.CENTER, spacing: { line: 240 },
      children: Array.isArray(c) ? c : [R(c, { size: 20, bold: tipo === 'h' })] })] });
  return new Table({ width: { size: larg.reduce((a, x) => a + x, 0), type: WidthType.DXA }, columnWidths: larg,
    alignment: AlignmentType.CENTER,
    rows: [new TableRow({ tableHeader: true, children: cab.map((c, i) => cel(c, i, 'h')) }),
           ...linhas.map((l, k) => new TableRow({ cantSplit: true, children: l.map((c, i) => cel(c, i, 'b', k)) }))] });
}
const hdr = t => [R(t, { size: 20, bold: true })];
const cabCA0 = [R('C', { size: 20, bold: true, italics: true }), R('A0', { size: 20, bold: true, sub: true }), R(' (mol/L)', { size: 20, bold: true })];
const cabT = ['10⁻⁶ min'];
function tabConv(rows, tempos, decMed) {
  const cab = [hdr('Ensaio'), hdr('Conversão'), ...tempos.map(t => hdr(t))];
  const linhas = [];
  rows.forEach(r => {
    linhas.push([r.ensaio, 'Medida', ...r.medida.map((x, i) => i === 0 ? '0' : v(x, decMed))]);
    linhas.push(['', 'Prevista', ...r.prevista.map(x => v(Math.max(x, 0), 3))]);
  });
  const w0 = 800, w1 = 1150, wr = Math.floor((9071 - w0 - w1) / tempos.length);
  return tabela(cab, linhas, [w0, w1, ...tempos.map(() => wr)]);
}
function tabMet(rows) {
  const cab = [hdr('Ensaio'), cabCA0, [R('η', { size: 20, bold: true, italics: true })], hdr('RMSE'), hdr('Erro máximo'),
               [R('R', { size: 20, bold: true, italics: true }), R('2', { size: 20, bold: true, sup: true })]];
  return tabela(cab, rows.map(r => [r.ensaio, v(r.C_A0, 2), v(r.eta, 2), v(r.RMSE, 3), v(r.Erro_max, 3), v(r.R2, 3)]),
                [1100, 1700, 1100, 1700, 1771, 1700]);
}
const T7 = ['10⁻⁶ min', '0,5 min', '1 min', '2 min', '3 min', '4 min', '5 min', '15 min'];
const T8 = ['10⁻⁶ min', '0,5 min', '1 min', '2 min', '3 min', '5 min', '15 min'];
const W = 600;  // largura das figuras em px (~15,9 cm)

const corpo = [
  secao('B.7 Modelo híbrido paralelo cooperativo: ensaios do planejamento original'),
  par([R('A Figura B.15 apresenta as curvas previstas pelo modelo híbrido paralelo cooperativo nos 16 ensaios, ao lado das do modelo white-box. A Tabela B.23 lista a conversão medida e a prevista em cada instante de amostragem, incluindo o instante t = 10⁻⁶ min, em que a conversão medida é nula por definição, e a Tabela B.24 reúne as métricas de cada ensaio.')], { indent: true, after: 120 }),
  img('figura_B15_paralelo_16_ensaios.png', W),
  legenda('Figura B.15', 'Conversão de zinco medida e prevista pelo modelo híbrido paralelo cooperativo e pelo modelo white-box nos 16 ensaios; o asterisco indica ensaio de teste cego'),
  fonte(),
  legenda('Tabela B.23', 'Conversão de zinco medida (Bortot Coelho, 2017) e prevista pelo modelo híbrido paralelo cooperativo em cada instante de amostragem dos 16 ensaios; o asterisco indica ensaio de teste cego'),
  tabConv(d.b7, T7, 2), fonte(),
  new Paragraph({ children: [new PageBreak()] }),
  legenda('Tabela B.24', 'Métricas do modelo híbrido paralelo cooperativo em cada ensaio do planejamento original (oito pontos por ensaio, incluindo t = 10⁻⁶ min); o asterisco indica ensaio de teste cego'),
  tabMet(d.b7), fonte(),
  new Paragraph({ children: [new PageBreak()] }),
  secao('B.8 Modelo híbrido paralelo cooperativo: ensaios novos'),
  par([R('A Figura B.16 apresenta as curvas previstas pelo modelo híbrido paralelo cooperativo nos quatro ensaios novos, ao lado das do modelo white-box. A Tabela B.25 lista a conversão medida e a prevista em cada instante de amostragem, incluindo o instante t = 10⁻⁶ min, e a Tabela B.26 reúne as métricas de cada ensaio.')], { indent: true, after: 120 }),
  img('ensaios_novos_paralelo.png', 390),
  legenda('Figura B.16', 'Conversão de zinco medida e prevista pelo modelo híbrido paralelo cooperativo e pelo modelo white-box nos quatro ensaios novos'),
  fonte(),
  legenda('Tabela B.25', 'Conversão de zinco medida e prevista pelo modelo híbrido paralelo cooperativo em cada instante de amostragem dos quatro ensaios novos'),
  tabConv(d.b8, T8, 3), fonte(),
  legenda('Tabela B.26', 'Métricas do modelo híbrido paralelo cooperativo em cada ensaio novo (sete pontos por ensaio, incluindo t = 10⁻⁶ min)'),
  tabMet(d.b8), fonte(),
];
const doc = new Document({ styles: { default: { document: { run: { font: FONT, size: 24 } } } },
  sections: [{ properties: { page: { size: { width: cm(21), height: cm(29.7) },
    margin: { top: cm(3), left: cm(3), bottom: cm(2), right: cm(2) } } }, children: corpo }] });
Packer.toBuffer(doc).then(buf => fs.writeFileSync('Apendice_B7_B8_paralelo.docx', buf));
