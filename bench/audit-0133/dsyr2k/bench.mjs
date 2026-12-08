// node bench.mjs <current|proto|ref|exact> <n> [upper|lower] [N|T]  -> median microseconds per call
// ref = bench/dsyr2k-opt/variants/v0-reference.js (the repo's preserved oracle); exact = ./ref.mjs (straight reference translation)
import { main } from '../dsyrk/common/benchcore.mjs';
await main( 'dsyr2k', new URL( '.', import.meta.url ).pathname.replace( /\/$/, '' ) );
