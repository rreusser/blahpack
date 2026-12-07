/**
* Property-based validation for dzasum, following the /blahpack-validate process.
*
* Step 0 classification: `z` -> complex scalar; Level-1 reduction over a pure
* complex vector; returns a real scalar. Property: dzasum = Σ(|Re(x_i)|+|Im(x_i)|)
* — note this is the L1-style component sum, NOT the sum of moduli — validated
* against the obvious-by-inspection oracle within a dimension-aware tolerance.
*/

import test from 'node:test';

// from lib/<pkg>/base/<routine>/test/ the repo root is five levels up:
import { RNG, scalar as S, schemes, check, layoutInvariant, SIZES } from '../../../../test/harness/index.js';
import { checked } from '../../../../test/harness/ledger.js';
import dzasum from './../lib/strided.js';

const sc = S.complex; // z-routine

// Independent oracle: Σ(|re|+|im|). dzasum sums the absolute values of the real
// and imaginary parts separately (NOT the complex modulus).
function oracle( values ) {
	let s = 0.0;
	let k;
	for ( k = 0; k < values.length; k++ ) {
		s += Math.abs( values[ k ].re ) + Math.abs( values[ k ].im );
	}
	return s;
}

// Step 2: property across the size sweep (incl. N=0,1) at stride 1.
test( 'dzasum: sum of |Re|+|Im| (size sweep)', function t() {
	SIZES.forEach( function eachN( n ) {
		const rng = new RNG( 0x100 + n ); // reproducible; log on failure
		const values = [];
		let i;
		for ( i = 0; i < n; i++ ) {
			values.push( sc.random( rng ) );
		}
		const X = schemes.realizeVector( sc, values, { 'stride': 1 } );
		const got = dzasum( n, X.data, X.args[ 0 ], X.args[ 1 ] );
		const exp = oracle( values );
		checked( 'dzasum', 'property', function run() {
			if ( !Number.isFinite( got ) ) {
				throw new Error( 'dzasum n='+n+': non-finite result '+got );
			}
			check.assertScaled( Math.abs( got - exp ), Math.abs( exp ), check.tol( n, 20 ), 'dzasum n='+n );
		});
	});
});

// Step 4: layout-invariance. NOTE: the reference DZASUM
// (data/lapack-3.12.1/BLAS/SRC/dzasum.f) accumulates one element at a time for ALL positive
// strides (no stride-1 unrolling), so every layout is mutually bit-exact.
// Unlike the reference, which returns 0 for INCX<=0, a negative stride walks
// the logical vector (stdlib convention; DIFFERENCES.md), so negative-stride
// layouts are in the invariance set too.
test( 'dzasum: bit-exact across offset/stride layouts, negative strides included', function t() {
	const n = 17;
	const SEED = 0xF00D;
	const positive = [
		{ 'stride': 1, 'lead': 0, 'tail': 0 },
		{ 'stride': 1, 'lead': 3, 'tail': 2 },
		{ 'stride': 2, 'lead': 1, 'tail': 0 },
		{ 'stride': 3, 'lead': 0, 'tail': 3 },
		{ 'stride': -1, 'lead': 4, 'tail': 1 },
		{ 'stride': -2, 'lead': 2, 'tail': 2 }
	];
	checked( 'dzasum', 'layout-invariance', function run() {
		layoutInvariant( positive, function build( layout ) {
			const rng = new RNG( SEED ); // identical values every variant
			const values = [];
			let i;
			for ( i = 0; i < n; i++ ) {
				values.push( sc.random( rng ) );
			}
			const X = schemes.realizeVector( sc, values, layout );
			const got = dzasum( n, X.data, X.args[ 0 ], X.args[ 1 ] );
			return [ got ];
		}, { 'label': 'dzasum layout invariance' } );
	});
});

// A zero stride sums the same element N times (stdlib convention; the
// reference returns 0 for INCX <= 0, see DIFFERENCES.md).
test( 'dzasum: a zero stride sums one element N times', function t() {
	const rng = new RNG( 0xF00D );
	const n = 17;
	const values = [];
	let i;
	for ( i = 0; i < n; i++ ) {
		values.push( sc.random( rng ) );
	}
	const X = schemes.realizeVector( sc, values, { 'stride': 1, 'lead': 4, 'tail': 1 } );
	const got = dzasum( n, X.data, 0, X.args[ 1 ] );
	let exp = 0.0;
	for ( i = 0; i < n; i++ ) {
		exp += Math.abs( values[ 0 ].re ) + Math.abs( values[ 0 ].im );
	}
	if ( !Object.is( got, exp ) ) {
		throw new Error( 'dzasum zero stride: expected '+exp+', got '+got );
	}
});
