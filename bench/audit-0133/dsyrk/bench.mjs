// node bench.mjs <current|proto|ref|exact> <n> [upper|lower] [N|T]  -> median microseconds per call
// ref = bench/dsyrk-opt/variants/v0-reference.js (the repo's preserved oracle); exact = ./ref.mjs (straight reference translation)
import { main } from '../dsyrk/common/benchcore.mjs';
await main( 'dsyrk', new URL( '.', import.meta.url ).pathname.replace( /\/$/, '' ) );
