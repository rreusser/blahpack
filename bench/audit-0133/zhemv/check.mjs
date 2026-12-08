import { check } from '../dgemv/harness.mjs';
import current from '../../../lib/blas/zhemv/lib/base.js';
import v0 from '../../../bench/zhemv-opt/variants/v0-reference.js';
const variants = { v0, current };
if ( process.argv.includes( '--proto' ) ) variants.proto = ( await import( './proto.js' ) ).default;
check( { dir: import.meta.dirname, kind: 'sy', cplx: 2, ops: [ 0, 1 ], opNames: [ 'upper', 'lower' ], kernel: 'zhemv', variants } );
