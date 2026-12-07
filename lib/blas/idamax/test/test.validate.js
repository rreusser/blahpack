/**
* Property-based validation for idamax, following the /blahpack-validate process.
*
* Step 0 classification: `d` -> real scalar; Level-1 reduction over a pure
* vector; returns an integer INDEX. Property: idamax returns the 0-based index
* of the first element with maximum |x_i|, validated against an independent
* inline argmax oracle (exact integer equality).
*
* Contract note: the reference IDAMAX returns 0 (Fortran, 1-based) for
* `N < 1 OR INCX <= 0`. The 0-based JS port returns -1 for `N < 1`, but
* walks a negative or zero stride like stdlib (DIFFERENCES.md), so the logical
* index is invariant across every layout, negative strides included.
*/

import test from 'node:test';

// from lib/<pkg>/base/<routine>/test/ the repo root is five levels up:
import { RNG, scalar as S, schemes, layoutInvariant, SIZES } from '../../../../test/harness/index.js';
import { checked } from '../../../../test/harness/ledger.js';
import idamax from './../lib/strided.js';

const sc = S.real; // d-routine

// Independent oracle: 0-based index of the first element of maximum |x_i|.
function argmaxAbs( values ) {
	let best = -1;
	let bestv = -1.0;
	let v, k;
	for ( k = 0; k < values.length; k++ ) {
		v = Math.abs( values[ k ] );
		if ( v > bestv ) {
			bestv = v;
			best = k;
		}
	}
	return best;
}

// Step 2: property across the size sweep (N >= 1) at stride 1, 2, 3. The
// LOGICAL index must be identical regardless of positive stride.
test( 'idamax: index of first max-|x| element (size + positive-stride sweep)', function t() {
	SIZES.forEach( function eachN( n ) {
		if ( n < 1 ) {
			return;
		}
		const rng = new RNG( 0x100 + n ); // reproducible; log on failure
		const values = [];
		let i;
		for ( i = 0; i < n; i++ ) {
			values.push( sc.random( rng ) );
		}
		const exp = argmaxAbs( values );
		[ 1, 2, 3 ].forEach( function eachStride( stride ) {
			const X = schemes.realizeVector( sc, values, { 'stride': stride } );
			const got = idamax( n, X.data, X.args[ 0 ], X.args[ 1 ] );
			checked( 'idamax', 'property', function run() {
				if ( got !== exp ) {
					throw new Error( 'idamax n='+n+' stride='+stride+': got index '+got+', expected '+exp );
				}
			});
		});
	});
});

// N < 1 yields the "no index" sentinel (-1 in the 0-based port). A zero
// stride sees one element N times, so its first occurrence, index 0, wins.
test( 'idamax: N<1 returns -1, a zero stride returns 0', function t() {
	const rng = new RNG( 0xF00D );
	const n = 17;
	const values = [];
	let i;
	for ( i = 0; i < n; i++ ) {
		values.push( sc.random( rng ) );
	}
	const X = schemes.realizeVector( sc, values, { 'stride': 1 } );

	// N < 1:
	if ( idamax( 0, X.data, 1, 0 ) !== -1 ) {
		throw new Error( 'idamax N=0: expected -1' );
	}
	// stride == 0:
	if ( idamax( n, X.data, 0, 0 ) !== 0 ) {
		throw new Error( 'idamax stride=0: expected 0' );
	}
});

// Step 4: layout-invariance across every layout, negative strides included
// (there is no unrolled path, so all strides share one arithmetic path and must
// give the int-exact index).
function buildIdamax( n, SEED, layout ) {
	const rng = new RNG( SEED ); // identical values every variant
	const values = [];
	let i;
	for ( i = 0; i < n; i++ ) {
		values.push( sc.random( rng ) );
	}
	const X = schemes.realizeVector( sc, values, layout );
	return [ idamax( n, X.data, X.args[ 0 ], X.args[ 1 ] ) ];
}

test( 'idamax: int-exact index across offset/stride layouts, negative strides included', function t() {
	const n = 17;
	const SEED = 0xF00D;
	const layouts = schemes.vectorLayouts();
	checked( 'idamax', 'layout-invariance', function run() {
		layoutInvariant( layouts, function build( layout ) {
			return buildIdamax( n, SEED, layout );
		}, { 'label': 'idamax layout invariance' } );
	});
});
