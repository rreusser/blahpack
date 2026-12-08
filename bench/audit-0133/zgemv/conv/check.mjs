import { check } from '../../dgemv/harness.mjs';
const variants = {};
for ( const v of [ 'cur', 'new-ns3', 'new-ns4', 'new-dotall' ] ) variants[ v ] = ( await import( './' + v + '.js' ) ).default;
if ( process.argv.includes( '--old' ) ) variants.old = ( await import( './base-old.js' ) ).default;
check( { dir: import.meta.dirname, kind: 'ge', cplx: 2, ops: [ 0, 1, 2 ], opNames: [ 'no-transpose', 'transpose', 'conjugate-transpose' ], kernel: 'zgemv', variants } );
