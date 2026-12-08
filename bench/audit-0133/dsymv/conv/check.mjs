// Bit-identity of the shipped dsymv (and scratch variants with small strips) against gfortran.
import fs from 'node:fs';
import { check } from './harness.mjs';
const dir = import.meta.dirname;
const src = fs.readFileSync( dir + '/../../../../lib/blas/dsymv/lib/base.js', 'utf8' );
// Variant: strip width 8, row walk from N = 0 (exercises strips and row kernels at small N)
fs.writeFileSync( dir + '/small-strip.js', src.replace( 'const NS = 512;', 'const NS = 8;' ).replace( 'const ROW_MIN = 128;', 'const ROW_MIN = 0;' ) );
fs.writeFileSync( dir + '/cols-only.js', src.replace( 'const ROW_MIN = 128;', 'const ROW_MIN = Infinity;' ) );
const current = ( await import( '../../../../lib/blas/dsymv/lib/base.js' ) ).default;
const small = ( await import( './small-strip.js' ) ).default;
const cols = ( await import( './cols-only.js' ) ).default;
const variants = { current, small, cols };
if ( process.argv.includes( '--old' ) ) variants.old = ( await import( './base-old.js' ) ).default;
if ( process.argv.includes( '--v0' ) ) variants.v0 = ( await import( '../../../dsymv-opt/variants/v0-reference.js' ) ).default;
check( { dir, kind: 'sy', cplx: 1, ops: [ 0, 1 ], opNames: [ 'upper', 'lower' ], kernel: 'dsymv', variants } );
