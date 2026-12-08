// node check.mjs [impl ...]   impls: ref v0 current proto (default: all that exist)
import { makeCases, runFortran, compare, report } from '../dsyrk/common/harness.mjs';
import { existsSync } from 'node:fs';
const K = 'zher2k';
const R = '../../..';
const all = { ref: './ref.mjs', v0: R + '/bench/' + K + '-opt/variants/v0-reference.js', current: R + '/lib/blas/' + K + '/lib/base.js', proto: './proto.mjs' };
let names = process.argv.slice( 2 ); if ( !names.length ) names = Object.keys( all );
const impls = {};
for ( const n of names ) { const p = all[ n ].startsWith( '.' ) ? new URL( all[ n ], import.meta.url ).pathname : all[ n ]; if ( existsSync( p ) ) impls[ n ] = ( await import( p ) ).default; }
const cases = makeCases( K );
runFortran( K, cases );
report( compare( K, cases, impls ) );
