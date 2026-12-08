// node check.mjs [impl ...]   impls: ref v0 current proto (default: all that exist)
import { makeCases, runFortran, compare, report } from './harness.mjs';
import { existsSync } from 'node:fs';
const K = 'dsyrk';
const R = '../../../..';
const all = { ref: './ref.mjs', v0: R + '/bench/' + K + '-opt/variants/v0-reference.js', current: R + '/lib/blas/' + K + '/lib/base.js', old: './old-base.mjs', proto: '../proto.mjs' };
let names = process.argv.slice( 2 ); if ( !names.length ) names = Object.keys( all );
const impls = {};
for ( const n of names ) { const p = all[ n ].startsWith( '.' ) ? new URL( all[ n ], import.meta.url ).pathname : all[ n ]; if ( existsSync( p ) ) impls[ n ] = ( await import( p ) ).default; }
const cases = makeCases( K, process.env.KBIG ? { Ns: [ 1, 4, 5, 8, 9, 13, 17 ] } : {} );
runFortran( K, cases );
report( compare( K, cases, impls ) );
