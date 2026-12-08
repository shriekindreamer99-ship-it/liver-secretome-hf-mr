import fs from "node:fs/promises";
import { join } from "node:path";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const [, , scratch, outputPath] = process.argv;
const input = JSON.parse(await fs.readFile(join(scratch, "workbook-input.json"), "utf8"));
const workbook = Workbook.create();
const font = "Helvetica Neue";
const ink = "#233B50";

function range(sheet, row, col, rows, cols) {
  return sheet.getRangeByIndexes(row - 1, col - 1, rows, cols);
}

function cell(sheet, row, col, value) {
  range(sheet, row, col, 1, 1).values = [[value]];
}

function header(sheet, name, title, notes, width) {
  sheet.showGridLines = false;
  sheet.getRange("A:A").format.columnWidth = 2.83203125;
  cell(sheet, 2, 1, "x");
  range(sheet, 2, 1, 1, 1).format.font = { name: font, size: 10, color: "#B5C8D2" };
  cell(sheet, 2, 2, title);
  const titleRow = range(sheet, 2, 2, 1, width);
  titleRow.format.font = { name: font, size: 14, bold: true, color: ink };
  titleRow.format.rowHeight = 22;
  titleRow.format.borders = { bottom: { style: "thin", color: "#B5C8D2" } };
  cell(sheet, 3, 2, name);
  range(sheet, 3, 2, 1, 1).format.font = { name: font, size: 10, color: "#527185" };
  for (const [i, line] of notes.entries()) {
    cell(sheet, i + 5, 2, line);
    range(sheet, i + 5, 2, 1, 1).format.font = { name: font, size: 10, italic: true, color: ink };
  }
}

function textWidth(value) {
  return [...String(value ?? "")].reduce((sum,c) => sum + (c.charCodeAt(0) > 0x2e7f ? 2 : 1),0);
}

function panel(sheet, block, pos, widths) {
  const { headers, values, types, title, sources } = block;
  if (title) {
    cell(sheet, pos, 1, "x");
    range(sheet, pos, 1, 1, 1).format.font = { name: font, size: 10, color: "#B5C8D2" };
    cell(sheet, pos, 2, title);
    const label = range(sheet,pos++,2,1,headers.length);
    label.format.fill="#E7F0F4";
    label.format.font={name:font,size:10,bold:true,color:ink};
    label.format.rowHeight=16;
    for (const source of sources) {
      cell(sheet,pos++,2,"Source file  "+source);
      range(sheet,pos-1,2,1,1).format.font={name:font,size:10,italic:true,color:"#527185"};
    }
  }
  const hdr=range(sheet,pos++,2,1,headers.length);
  hdr.values=[headers];
  hdr.format.font={name:font,size:10,bold:true,color:ink};
  hdr.format.fill="#F2F2F2";
  hdr.format.wrapText=true;
  hdr.format.horizontalAlignment="center";
  hdr.format.verticalAlignment="center";
  const wraps=headers.map((v,i)=>Math.ceil(textWidth(v)/(widths[i]-3)));
  hdr.format.rowHeight=Math.max(14,14*Math.max(...wraps));
  const firstRow=pos;
  const bodyRange=range(sheet,firstRow,2,values.length,headers.length);
  bodyRange.values=values;
  bodyRange.format.font={name:font,size:10,color:ink};
  bodyRange.format.rowHeight=14;
  bodyRange.format.verticalAlignment="center";
  const tallRows=new Map();
  for (const [i,kind] of types.entries()) {
    const bodyCol=range(sheet,firstRow,i+2,values.length,1);
    if (kind!=="text") {
      bodyCol.format.horizontalAlignment="right";
      const useExp=kind==="float" && values.some(row=>typeof row[i]==="number" && row[i]!==0 && Math.abs(row[i])<0.0001);
      bodyCol.setNumberFormat(kind==="int"?"#,##0":useExp?"[=0]0;0.000000E+00":"0.000000");
    } else {
      bodyCol.format.horizontalAlignment="left";
      if (values.some(row=>textWidth(row[i])>widths[i]-3)) {
        bodyCol.format.wrapText=true;
        for (const [j,row] of values.entries()) {
          const size=Math.ceil(textWidth(row[i])/(widths[i]-3));
          if (size>1) tallRows.set(j,Math.max(tallRows.get(j)||1,size));
        }
      }
    }
  }
  for (const [j,height] of tallRows) range(sheet,firstRow+j,2,1,headers.length).format.rowHeight=14*height;
  return {next:firstRow+values.length+2,firstRow};
}

function computeWidths(blocks) {
  const count=Math.max(...blocks.map(b=>b.headers.length));
  const widths=Array(count).fill(14);
  for (const b of blocks) {
    for (const [i,h] of b.headers.entries()) {
      const high=Math.min(50,Math.max(...b.values.map(r=>textWidth(r[i])),textWidth(h)));
      const width=b.types[i]==="text"?Math.min(52,Math.max(15,high+3)):Math.min(35,Math.max(18,textWidth(h)+2));
      widths[i]=Math.max(widths[i],width);
    }
  }
  return widths;
}

const index=workbook.worksheets.add("Index");
const ordered=Object.entries(input.blueprint).map(([id,record])=>["S"+id,...record]);
const idxBlock={headers:["Table","English title","Placement or worksheet"],types:["text","text","text"],values:ordered,sources:[]};
const idxWidths=[11,90,41];
header(index,"Index","Supplemental Data",["Tables S1–S9 are in the manuscript supplement. Tables S10–S26 appear here.",
  "Field definitions and units are in the Dictionary. Source filenames appear above every panel."],3);
idxWidths.forEach((w,i)=>range(index,2,i+2,1,1).format.columnWidth=w);
panel(index,idxBlock,8,idxWidths);

const renderRanges=new Map([["Index","A1:D15"]]);
for (const spec of input.sheets) {
  const sheet=workbook.worksheets.add(spec.name);
  const widths=computeWidths(spec.blocks);
  header(sheet,spec.name,spec.id+"  "+spec.title,[spec.status,spec.units,spec.missing],widths.length);
  widths.forEach((w,i)=>range(sheet,2,i+2,1,1).format.columnWidth=w);
  let position=9;
  let frozen=false;
  for (const b of spec.blocks) {
    const result=panel(sheet,b,position,widths);
    if (!frozen) {
      sheet.freezePanes.freezeRows(result.firstRow-1);
      frozen=true;
    }
    position=result.next;
  }
  renderRanges.set(spec.name,"A1:G15");
  console.log(spec.name+" ready");
}
const dictionary=workbook.worksheets.add("Dictionary");
const dictWidths=[12,43,38,72,34];
const db={headers:["Table","Panel","Exact workbook field","Field definition","Unit"],values:input.dictionary,
          types:["text","text","text","text","text"],sources:[]};
header(dictionary,"Dictionary","Supplemental Data Field Dictionary",
       ["Source field names are retained for traceability. Read the worksheet's units and missingness notes with the field definitions."],5);
dictWidths.forEach((w,i)=>range(dictionary,2,i+2,1,1).format.columnWidth=w);
panel(dictionary,db,8,dictWidths);
dictionary.freezePanes.freezeRows(8);
renderRanges.set("Dictionary","A1:F15");

workbook.recalculate();
const file=await SpreadsheetFile.exportXlsx(workbook);
await file.save(outputPath);
const example=await workbook.inspect({kind:"region",sheetId:"S20 Out-of-pool HF calibration",range:"B12:J15",maxChars:850,tableMaxRows:3,tableMaxCols:8});
console.log(example.ndjson);
for (const [name,r] of renderRanges) {
  try {
    const png=await workbook.render({sheetName:name,range:r,format:"png",scale:0.75});
    await fs.writeFile(join(scratch,"preview-"+name.split(" ")[0]+".png"),new Uint8Array(await png.arrayBuffer()));
  } catch (error) {
    console.warn("Preview error for "+name+": "+error.message);
  }
}

