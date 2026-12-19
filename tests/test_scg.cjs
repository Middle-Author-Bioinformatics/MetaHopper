const assert=require('node:assert/strict'),{scgEstimate}=require('../helper_script/_internal/metahopper_v2.js');
assert.deepEqual(scgEstimate([{scg:{A:2}},{scg:{B:1}}],4),{unique:2,extra:1,completeness:50,redundancy:25});
assert.deepEqual(scgEstimate([{scg:{A:2}},{scg:{A:1,B:1}}],4),{unique:2,extra:2,completeness:50,redundancy:50});
assert.deepEqual(scgEstimate([{scg:{A:2}},{scg:{B:1}}],104),{unique:2,extra:1,completeness:200/104,redundancy:100/104});
assert.deepEqual(scgEstimate([{scg:{}}],104),{unique:0,extra:0,completeness:0,redundancy:0});
assert.equal(scgEstimate([{}, {scg:{}}],104),null);
assert.equal(scgEstimate([{scg:{A:1}}],null),null);
assert.deepEqual(scgEstimate([],104),{unique:0,extra:0,completeness:0,redundancy:0});
console.log('Live SCG completeness, true extra copies, union of contigs, zero hits and missing data passed');
