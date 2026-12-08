// node [--import exact-mode] check.mjs <path-to-impl> ...
import { makeCases, runFortran, compare, report } from './harness.mjs';
import { resolve } from 'node:path';
const impls = {};
for ( const p of process.argv.slice( 2 ) ) impls[ p ] = ( await import( resolve( p ) ) ).default;
const cases = makeCases( 'zher2k' );
runFortran( 'zher2k', cases );
report( compare( 'zher2k', cases, impls ) );
