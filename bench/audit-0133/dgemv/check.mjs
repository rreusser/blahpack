import { check, } from './harness.mjs';
import current from '../../../lib/blas/dgemv/lib/base.js';
import v0 from '../../../bench/dgemv-opt/variants/v0-reference.js';
const variants = { v0, current };
if ( process.argv.includes( '--proto' ) ) variants.proto = ( await import( './proto.js' ) ).default;
check( { dir: import.meta.dirname, kind: 'ge', cplx: 1, ops: [ 0, 1 ], opNames: [ 'no-transpose', 'transpose' ], kernel: 'dgemv', variants } );
