import { test } from 'node:test';
import assert from 'node:assert/strict';
import { area, square, path, delays, limit, differences, probe } from '../math.js';

function near(a, b, tol = 1e-12) {
  assert.ok(Math.abs(a - b) < tol, `${a} ≠ ${b}`);
}

test('midpoints reproduce both probes of the fixed square', () => {
  function evaluate(a,b) {
    const edges = [];
    for (const sign of [-1,1]) {
      for (let i=0; i<a; i++) edges.push([-1+(2*i+1)/a,sign,1,0,2/a]);
      for (let i=0; i<b; i++) edges.push([sign,-1+(2*i+1)/b,0,1,2/b]);
    }
    return [[1,0],[0,1]].map(([u,v]) => edges.reduce((s,[x,y,dx,dy,l]) =>
      s + l * Math.exp(-(x*x+y*y)/2) * (u*dx+v*dy)**2, 0));
  }
  const [a,b] = evaluate(8,16);
  near(a,probe(8)); near(b,probe(16));
  assert.notEqual(a,b);
});

test('worst case, single-loop identity, reversal and exact control', () => {
  const expected = [.03510523,.03414452,.03391106,.03385310,.03383864];
  expected.forEach((value,i) => {
    const n = 4 * 2**i;
    const result = square({n,repeat:true});
    near(result.single,(probe(n)-probe(2*n))**2,1e-19);
    near(result.total,value,1e-7);
    near(square({n}).total*n**4,result.total);
    near(square({n,repeat:true,reverse:true}).total,-result.total);
    assert.equal(square({n,repeat:true,exact:true}).total,0);
  });
  const error = n => square({n,repeat:true}).total - limit;
  near(error(32) / error(64), 4, .01);
});

test('cyclic shifts, reversal, figure eight and retracing', () => {
  for (let phase=0;phase<64;phase++) {
    for (const reverse of [false,true]) {
      near(area(path({phase,reverse})), (reverse?-1:1)*32*Math.sin(2*Math.PI/64));
      near(area(path({phase,reverse,eight:true})),0);
    }
  }
  near(area([[0,0],[1,1],[0,1],[1,1]]),0);
});

test('opposite delays tie on all three baselines', () => {
  for (let d=0;d<=180;d+=5) {
    const [a,b] = delays(d);
    for (const key of ['frame','difference','gap']) near(a[key],b[key]);
    near(a.frame,Math.SQRT2*Math.sin(d*Math.PI/360));
    near(a.difference,2*Math.sin(Math.PI/64)*a.frame);
    near(a.signed,area(path())*Math.cos(d*Math.PI/180));
  }
  assert.deepEqual(differences([[0,0],[2,3]]),[[2,3],[-2,-3]]);
});
