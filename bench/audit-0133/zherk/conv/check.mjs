// node check.mjs [new|old|ref]...  (env: ZEROS=1, NONFINITE=1, BIGK=1 NS=..)
import { makeCases, runFortran, compare, report } from './harness.mjs';
const all = { new: '../../../../lib/blas/zherk/lib/base.js', old: './old-base.js', nozs: './nozs.js', ref: '../ref.mjs' };
let names = process.argv.slice( 2 ); if ( !names.length ) names = [ 'new' ];
const impls = {};
for ( const n of names ) impls[ n ] = ( await import( new URL( all[ n ], import.meta.url ).pathname ) ).default;
const opts = {};
if ( process.env.NS ) opts.Ns = process.env.NS.split( ',' ).map( Number );
const cases = makeCases( 'zherk', opts );
runFortran( 'zherk', cases );
report( compare( 'zherk', cases, impls ) );
