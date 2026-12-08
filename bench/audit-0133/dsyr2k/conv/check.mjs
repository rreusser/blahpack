// node check.mjs [impl ...]   impls: ref old new (default: all)
import { makeCases, runFortran, compare, report } from './common/harness.mjs';
const R = '../../../..';
const here = ( p ) => new URL( p, import.meta.url ).pathname;
const all = { ref: here( '../ref.mjs' ), old: here( './old-base.js' ), new: here( R + '/lib/blas/dsyr2k/lib/base.js' ) };
let names = process.argv.slice( 2 ); if ( !names.length ) names = Object.keys( all );
const impls = {};
for ( const n of names ) impls[ n ] = ( await import( all[ n ] ) ).default;
const cases = makeCases( 'dsyr2k' );
runFortran( 'dsyr2k', cases );
report( compare( 'dsyr2k', cases, impls ) );
