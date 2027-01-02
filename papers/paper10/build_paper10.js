// Typeset papers/paper10/README.md into 10_空洞与冗余度.docx.
//
// Needs the npm `docx` package; point DOCX_MODULES at a node_modules dir that
// contains it (this repo has no JS dependency of its own, so it is not vendored).
//   node build_paper10.js            # reads README.md, writes the .docx next to it
//
// Markup understood (a deliberately tiny subset, matching what README.md uses):
//   # / ## / ###            headings
//   - item / * item         bullets
//   | a | b |               table rows (a line of --- starts the header separator)
//   ``` fenced              monospace block
//   > line                  blockquote box
//   **bold** and `code`     inline
const fs = require('fs');
const path = require('path');
process.env.NODE_PATH = process.env.DOCX_MODULES || process.env.NODE_PATH;
require('module').Module._initPaths();
const { Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell,
        HeadingLevel, WidthType } = require('docx');

const HERE = __dirname;
const src = fs.readFileSync(path.join(HERE, 'README.md'), 'utf8');
const FONT = 'Microsoft YaHei';
const MONO = 'Consolas';
const lines = src.split(/\r?\n/);

const runs = (txt, o = {}) => {
  const out = [];
  const parts = String(txt).split(/(\*\*[^*]+\*\*|`[^`]+`)/g).filter(s => s !== '');
  for (const p of parts) {
    if (/^\*\*.*\*\*$/.test(p)) {
      out.push(new TextRun({ text: p.slice(2, -2), bold: true, size: o.size || 21,
        font: o.font || FONT, color: o.color }));
    } else if (/^`.*`$/.test(p)) {
      out.push(new TextRun({ text: p.slice(1, -1), font: MONO, size: (o.size || 21) - 2 }));
    } else {
      out.push(new TextRun({ text: p, size: o.size || 21, font: o.font || FONT,
        bold: o.bold, color: o.color, italics: o.italics }));
    }
  }
  return out.length ? out : [new TextRun({ text: '', size: 21, font: FONT })];
};

const children = [];
let inCode = false, codeBuf = [], tableBuf = null;

const flushTable = () => {
  if (!tableBuf || !tableBuf.length) { tableBuf = null; return; }
  const rows = tableBuf.map((cells, ri) => new TableRow({
    tableHeader: ri === 0,
    children: cells.map(c => new TableCell({
      width: { size: Math.floor(9000 / cells.length), type: WidthType.DXA },
      children: [new Paragraph({ children: runs(c, { size: 19, bold: ri === 0 }) })] })),
  }));
  children.push(new Table({ rows }));
  children.push(new Paragraph({ children: [new TextRun({ text: '' })] }));
  tableBuf = null;
};

for (const raw of lines) {
  const l = raw.replace(/\s+$/, '');
  if (/^```/.test(l)) {
    if (inCode) {
      for (const cl of codeBuf) children.push(new Paragraph({
        children: [new TextRun({ text: cl, font: MONO, size: 18 })] }));
      codeBuf = [];
    }
    inCode = !inCode;
    continue;
  }
  if (inCode) { codeBuf.push(l); continue; }
  if (/^\|/.test(l)) {
    if (/^\|[\s:|-]+\|?$/.test(l)) continue;           // header separator
    const cells = l.replace(/^\|/, '').replace(/\|$/, '').split('|').map(s => s.trim());
    if (!tableBuf) tableBuf = [];
    tableBuf.push(cells);
    continue;
  }
  flushTable();
  if (!l.trim()) { continue; }
  if (/^---+$/.test(l)) { continue; }
  let m;
  if ((m = l.match(/^(#{1,4})\s+(.*)$/))) {
    const lvl = [HeadingLevel.HEADING_1, HeadingLevel.HEADING_2, HeadingLevel.HEADING_3,
                 HeadingLevel.HEADING_4][m[1].length - 1];
    children.push(new Paragraph({ heading: lvl, children: runs(m[2], { bold: true }) }));
  } else if ((m = l.match(/^[-*]\s+(.*)$/))) {
    children.push(new Paragraph({ children: runs(m[1]), bullet: { level: 0 } }));
  } else if ((m = l.match(/^>\s?(.*)$/))) {
    children.push(new Paragraph({ children: runs(m[1], { italics: true }) }));
  } else if ((m = l.match(/^\d+\.\s+(.*)$/))) {
    children.push(new Paragraph({ children: runs(m[1]) }));
  } else {
    children.push(new Paragraph({ children: runs(l) }));
  }
}
flushTable();

const doc = new Document({
  creator: 'TOE-Computational-Experiments',
  title: '论文 10：空洞数量给冗余度设上限，但不给它定刻度',
  sections: [{ properties: { page: { margin: { top: 1000, bottom: 1000, left: 1000, right: 1000 } } },
    children }],
});
const out = path.join(HERE, '10_空洞与冗余度.docx');
Packer.toBuffer(doc).then(b => {
  fs.writeFileSync(out, b);
  console.log('OK ' + path.basename(out) + ' ' + Math.round(b.length / 1024) + ' KB · 段落 ' + children.length);
});
