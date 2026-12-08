import { check } from '../dgemv/harness.mjs';
import current from '../../../lib/blas/zgemv/lib/base.js';
import v0 from '../../../bench/zgemv-opt/variants/v0-reference.js';
const variants = { v0, current };
if ( process.argv.includes( '--proto' ) ) variants.proto = ( await import( './proto.js' ) ).default;
check( { dir: import.meta.dirname, kind: 'ge', cplx: 2, ops: [ 0, 1, 2 ], opNames: [ 'no-transpose', 'transpose', 'conjugate-transpose' ], kernel: 'zgemv', variants } );
