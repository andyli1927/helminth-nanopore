// Browser regression tests. Only generated numbers are embedded in this fixture.
const {chromium} = require("playwright-core");
const fs = require("node:fs");
const assert = require("node:assert/strict");

function fixture(id, factor) {
  const lens = {}, quality = {};
  const rows = ["BC01", "BC02", "BC03", "BC04", "Unclassified"].map((barcode,i)=>{
    const reads = [100,200,300,400,50][i]*factor, bases = 1200*reads;
    lens[barcode]=[0,0,reads,0,0,0,0,0,0,0];
    quality[barcode]=[0,bases/10,bases/10,bases*.8];
    return {barcode,reads,bases,median_bp:1200,n50_bp:1200,reads_lt_1kb:0,
            q20_bases:bases*.9,q30_bases:bases*.8};
  });
  lens.Total=[0,0,1050*factor,0,0,0,0,0,0,0];
  const checks=rows.slice(0,4).map(({barcode,reads})=>({barcode,metric:"reads",
    observed:reads,reported:reads,compared:reads,status:"Match"}));
  return {id,title:"Synthetic experiment "+id,demo:true,rows,lens,quality,checks};
}
const markup=fs.readFileSync("dashboard-template.html","utf8");
const html=runs=>markup.replace("__HNAP_PAYLOAD__",Buffer.from(JSON.stringify(runs)).toString("base64"));
async function main(){
 const browser=await chromium.launch({channel:"chrome",headless:true});
 fs.mkdirSync("layout-screens",{recursive:true});
 try {
  for (const width of [320,390,768,1440]){
   const page=await browser.newPage({viewport:{width,height:900}});
   page.setDefaultTimeout(6000);
   const errors=[];
   page.on("pageerror",e=>errors.push(e.message));
   await page.route("**/*",route=>route.abort());
   const check=async state=>{
    const issues=await page.evaluate(()=>{
     const out=[];
     if(document.documentElement.scrollWidth>innerWidth+1)out.push("page overflow");
     const nodes=[...document.querySelectorAll("button,select,article,.bin b,.bin span,.studyrow b,.diff,.rname,nav")];
     for(const item of nodes){
       if(!item.getClientRects().length)continue;
       if(item.scrollWidth>item.clientWidth+2 && item.clientWidth)
         out.push("clipped: "+item.textContent.trim().slice(0,30));
     }
     const rects=[...document.querySelectorAll("nav button,.tiles article,.plots .panel")].filter(x=>x.offsetWidth).map(x=>x.getBoundingClientRect());
     for(let i=0;i<rects.length;i++)for(const b of rects.slice(i+1)){
       const a=rects[i];
       if(Math.min(a.right,b.right)>Math.max(a.left,b.left)+1 &&
          Math.min(a.bottom,b.bottom)>Math.max(a.top,b.top)+1)out.push("overlap");
     }
     return out;
    });
    await page.screenshot({path:"layout-screens/"+width+"-"+state+".png",fullPage:true});
    assert.deepEqual([...errors,...issues],[],width+" "+state+" "+[...errors,...issues].join(", "));
    console.log("PASS",width,state);
   };
   await page.setContent(html({runs:[fixture("A",1),fixture("B",2)]}));
   await page.waitForSelector(".studyrow");
   await check("study");
   await page.selectOption("#baseline","1");
   await page.selectOption("#measure","q30_pct");
   await page.check("#studyUn");
   await check("percentages");
   await page.click('[data-index="0"]');
   assert.equal(await page.textContent("article strong"),"1,050");
   await check("overview");
   await page.uncheck("#unclassified");
   await page.click('[data-unit="bases"]');
   await page.selectOption("#group","BC04");
   assert.equal(await page.textContent("article strong"),"400");
   await check("focused");
   const download=page.waitForEvent("download");
   await page.click("#export");
   assert.match(fs.readFileSync(await (await download).path(),"utf8"),/BC04,400,/);
   await page.click("#comparison");
   assert.match(await page.textContent(".notice"),/4 of 4/);
   await check("comparison");
   await page.click("#study");
   await page.waitForSelector(".studyrow");
   await page.close();
   const single=await browser.newPage({viewport:{width,height:900}});
   await single.setContent(html(fixture("Single",1)));
   assert.equal(await single.isVisible("#study"),false);
   assert.equal(await single.textContent("article strong"),"1,000");
   assert.equal(await single.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),true);
   await single.close();
   console.log("PASS",width,"single-run");
  }
 } finally {await browser.close();}
}
main().catch(e=>{console.error(e);process.exitCode=1});
