import { chromium } from 'playwright';
import { resolve } from 'node:path';

const target='https://pmc.ncbi.nlm.nih.gov/articles/instance/12912791/bin/NIHMS2137982-supplement-005031_-_Supplemental_Tables.xlsx';
const output=resolve('work/observational_precheck/njoroge/NIHMS2137982_Supplemental_Tables.xlsx');
const browser=await chromium.launch({executablePath:'/Applications/Google Chrome.app/Contents/MacOS/Google Chrome', headless:true, timeout:8000});
try {
  const tab=await browser.newPage({acceptDownloads:true});
  const download=tab.waitForEvent('download',{timeout:25000});
  const ready=tab.goto(target,{waitUntil:'commit',timeout:12000}).catch(e=>console.log('navigation',e.message.slice(0,140)));
  const file=await download.catch(()=>null);
  await ready;
  if (file) {
    await file.saveAs(output);
    console.log('Download completed',file.suggestedFilename(),output);
  } else {
    console.log('No download after normal browser navigation',await tab.title());
    console.log((await tab.locator('body').innerText({timeout:3000})).slice(0,150));
  }
} finally { await browser.close(); }
