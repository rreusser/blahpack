import { check } from '../dgemv/harness.mjs';
import current from '../../../lib/blas/dsymv/lib/base.js';
import v0 from '../../../bench/dsymv-opt/variants/v0-reference.js';
const variants = { v0, current };
if ( process.argv.includes( '--proto' ) ) variants.proto = ( await import( './proto.js' ) ).default;
check( { dir: import.meta.dirname, kind: 'sy', cplx: 1, ops: [ 0, 1 ], opNames: [ 'upper', 'lower' ], kernel: 'dsymv', variants } );
