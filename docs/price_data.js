/* Stumpage and carbon-content inputs.
   Prices: Maine Forest Service, 2024 Stumpage Price Report (published 23 Dec 2025), statewide averages, volume weighted. Printed in whole dollars.
   Product mix, board feet per m3 and CO2 per m3: US Forest Service FIA (EVALID 232401), statewide, trees cut (GRM CUT1/CUT2, 5 in. and larger) in the 2015 to 2024 remeasurements,
   volumes from each cut tree's earlier live record. Pulpwood tons per m3 uses MFS tons per cord and the MFS rule of thumb 1 MBF = 2 cords. */
const PRICES = {
  src:'MFS 2024 Stumpage Price Report, all counties',
  m3perMBF: 1/0.1775,            // FIA: net sawlog cubic volume per MBF (VOLBFNET basis; MFS report does not name its log rule)
  cordsPerMBF: 2,
  // key: [label, share of cut volume, sawlog share of volume, MBF per m3 of sawlog volume, Mg CO2 per m3, sawlog $/MBF (reports), pulp $/ton (reports), tons per cord]
  g:{
   spruce_fir:   ['Spruce and fir',   .3491,.5124,.1678,1.217,108,'478',  4,'283',2.1],
   maple_red:    ['Red maple',        .1057,.3215,.2132,1.716,183,'459',  7,'1,077',2.25],
   white_pine:   ['White pine',       .1257,.8980,.1714,1.090,208,'949',  2,'308',2.15],
   maple_sugar:  ['Sugar maple',      .0655,.5472,.2108,1.739,251,'378',  7,'1,077',2.7],
   hemlock:      ['Hemlock',          .0724,.7191,.1517,1.281, 69,'513',  3,'171',2.4],
   aspen_poplar: ['Aspen and poplar', .0503,.4365,.2077,1.401, 76,'97',   9,'112',2.15],
   birch_yellow: ['Yellow birch',     .0490,.4867,.2052,1.639,204,'317',  7,'1,077',2.7],
   beech:        ['Beech',            .0426,.2485,.2114,1.557,115,'49',   7,'1,077',2.25],
   birch_white:  ['White birch',      .0404,.1104,.1986,1.580,223,'349',  7,'1,077',2.25],
   oak_red:      ['Red oak',          .0313,.5706,.1781,1.865,293,'559',  7,'1,077',2.7],
   cedar_larch:  ['Cedar and larch',  .0306,.6359,.1439,1.121, 81,'44',  20,'24',1.7],
   ash:          ['Ash',              .0302,.3920,.1974,1.547,231,'435',  7,'1,077',2.25],
   other_hw:     ['Other hardwood',   .0042,0,0,1.900,0,'',               7,'1,077',2.7],
   red_pine:     ['Red pine',         .0028,.7542,.1762,1.149, 67,'97',   4,'12',2.15]
  }
};
// Statewide averages by year, same sources (MFS Stumpage Price Reports 2021 to 2024, all counties): [sawlog $/MBF, pulpwood $/ton] per FIA species group.
// 2020 is omitted: its statewide sawlog table lacks white pine in the text layer. Values for 2021 to 2023 were read from the OCR text layer of each report; verify before citing.
PRICES.yr = {
  2021:{spruce_fir:[148,4],maple_red:[197,5],white_pine:[176,3],maple_sugar:[353,5],hemlock:[62,3],aspen_poplar:[83,5],birch_yellow:[217,5],beech:[119,5],birch_white:[160,5],oak_red:[311,5],cedar_larch:[101,19],ash:[213,5],other_hw:[0,5],red_pine:[44,2]},
  2022:{spruce_fir:[174,4],maple_red:[195,8],white_pine:[202,3],maple_sugar:[315,8],hemlock:[67,3],aspen_poplar:[59,10],birch_yellow:[233,8],beech:[104,8],birch_white:[213,8],oak_red:[321,8],cedar_larch:[87,15],ash:[221,8],other_hw:[0,8],red_pine:[33,13]},
  2023:{spruce_fir:[143,5],maple_red:[187,9],white_pine:[229,2],maple_sugar:[274,9],hemlock:[50,4],aspen_poplar:[106,12],birch_yellow:[259,9],beech:[101,9],birch_white:[257,9],oak_red:[285,9],cedar_larch:[77,19],ash:[248,9],other_hw:[0,9],red_pine:[59,2]},
  2024:{}
};
for(const k in PRICES.g){ PRICES.yr[2024][k]=[PRICES.g[k][5],PRICES.g[k][7]]; }
function stumpageBlend(sawMult, pulpMult, year){
  const Y=PRICES.yr[year||2024];
  const m3cord = PRICES.m3perMBF/PRICES.cordsPerMBF; let S=0,saw=0,pulp=0,co2=0,sf=0;
  for(const k in PRICES.g){ const x=PRICES.g[k]; S+=x[1]; }
  for(const k in PRICES.g){ const x=PRICES.g[k], w=x[1]/S;
    saw  += w * x[2] * Y[k][0] * x[3] * sawMult;                       // $ per m3 of removed volume
    pulp += w * (1-x[2]) * Y[k][1] * (x[9]/m3cord) * pulpMult;
    co2  += w * x[4]; sf += w*x[2]; }
  return {total:saw+pulp, saw, pulp, co2, sawShare:sf};
}
if (typeof module!=='undefined') module.exports={PRICES,stumpageBlend};
