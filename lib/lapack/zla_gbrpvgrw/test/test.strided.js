/* eslint-disable no-restricted-syntax */

// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zla_gbrpvgrw from './../lib/strided.js';
import noGrowth from './fixtures/no_growth.json' with { type: 'json' };
import ncolsZero from './fixtures/ncols_zero.json' with { type: 'json' };
import singleElementGrowth from './fixtures/single_element_growth.json' with { type: 'json' };
import growthFactor from './fixtures/growth_factor.json' with { type: 'json' };
import zeroUmax from './fixtures/zero_umax.json' with { type: 'json' };
import tridiagonal from './fixtures/tridiagonal.json' with { type: 'json' };
import ncolsLessThanN from './fixtures/ncols_less_than_n.json' with { type: 'json' };
import widerBand from './fixtures/wider_band.json' with { type: 'json' };
import complexValues from './fixtures/complex_values.json' with { type: 'json' };


// FUNCTIONS //

function approxEqual( actual, expected, tol, msg ) {
	const abs = Math.abs( actual - expected );
	const ref = ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( abs <= tol * ref, msg + ' got=' + actual + ' expected=' + expected );
}

/**
* Builds a column-major Fortran band array from 1-based `[ row, col, re, im ]` entries.
*
* @private
* @param {integer} ld - leading dimension
* @param {integer} ncol - number of columns
* @param {Array} entries - entries
* @returns {Complex128Array} band array
*/
function band( ld, ncol, entries ) {
	const out = new Float64Array( 2 * ld * ncol );
	let k;
	let e;
	for ( k = 0; k < entries.length; k++ ) {
		e = entries[ k ];
		out[ 2 * ( ( e[ 1 ] - 1 ) * ld + ( e[ 0 ] - 1 ) ) ] = e[ 2 ];
		out[ ( 2 * ( ( e[ 1 ] - 1 ) * ld + ( e[ 0 ] - 1 ) ) ) + 1 ] = e[ 3 ];
	}
	return new Complex128Array( out.buffer );
}


// TESTS //

test( 'zla_gbrpvgrw: main export is a function', function t() {
	assert.strictEqual( typeof zla_gbrpvgrw, 'function', 'is a function' );
});

test( 'zla_gbrpvgrw: throws RangeError for negative N', function t() {
	assert.throws( function f() {
		zla_gbrpvgrw( -1, 0, 0, 0, new Complex128Array( 1 ), 1, 1, 0, new Complex128Array( 1 ), 1, 1, 0 );
	}, RangeError );
});

test( 'zla_gbrpvgrw: ncols=0 returns 1', function t() {
	const AB = new Complex128Array( 4 );
	const AFB = new Complex128Array( 4 );
	const r = zla_gbrpvgrw( 2, 0, 0, 0, AB, 1, 1, 0, AFB, 1, 1, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'zla_gbrpvgrw: diagonal-only band (kl=0, ku=0) unit ratio', function t() {
	// 3x3 diagonal A = diag(1,2,3). Band storage: LDAB=1, 1 row of N entries.
	// AB[0,j] = A[j,j].
	const N = 3;
	const AB = new Complex128Array( [ 1, 0, 2, 0, 3, 0 ] );
	const AFB = new Complex128Array( [ 1, 0, 2, 0, 3, 0 ] );

	// strideAB1=1 (row stride), strideAB2=1 (col stride for LDAB=1)
	const r = zla_gbrpvgrw( N, 0, 0, N, AB, 1, 1, 0, AFB, 1, 1, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gbrpvgrw: diagonal with growth', function t() {
	// A diag = (1, 1, 1); AFB diag = (5, 1, 1) -> col 0 ratio 1/5 = 0.2
	const N = 3;
	const AB = new Complex128Array( [ 1, 0, 1, 0, 1, 0 ] );
	const AFB = new Complex128Array( [ 5, 0, 1, 0, 1, 0 ] );
	const r = zla_gbrpvgrw( N, 0, 0, N, AB, 1, 1, 0, AFB, 1, 1, 0 );
	approxEqual( r, 0.2, 1e-12, 'rpvgrw' );
});

test( 'zla_gbrpvgrw: zero umax leaves rpvgrw unchanged', function t() {
	// AFB column 0 entirely zero -> umax=0 branch.
	const N = 1;
	const AB = new Complex128Array( [ 5, 0 ] );
	const AFB = new Complex128Array( [ 0, 0 ] );
	const r = zla_gbrpvgrw( N, 0, 0, N, AB, 1, 1, 0, AFB, 1, 1, 0 );
	assert.strictEqual( r, 1.0 );
});

test( 'zla_gbrpvgrw: tridiagonal (kl=1, ku=1) unit ratio', function t() {
	// 3x3 tridiag with kl=1, ku=1.
	// LDAB = kl+ku+1 = 3 for AB, LDAFB = 2*kl+ku+1 = 4 for AFB.
	// AB layout (col-major, LDAB=3): rows are [super, diag, sub] for each column.
	// AB[ku + i - j][j] = A[i][j], 0 <= ku+i-j < kl+ku+1
	// For kd=ku=1:
	//   Col 0: row 1 (diag) = A[0,0]; row 2 (sub) = A[1,0]; row 0 (super) unused (i=j-1=-1)
	//   Col 1: row 0 = A[0,1]; row 1 = A[1,1]; row 2 = A[2,1]
	//   Col 2: row 0 = A[1,2]; row 1 = A[2,2]; row 2 unused
	// A = [[2,1,0],[1,3,1],[0,1,4]]
	// AB col-major: [_, 2, 1,  1, 3, 1,  1, 4, _]
	const N = 3;
	const LDAB = 3;
	const AB = new Complex128Array([
		0, 0, 2, 0, 1, 0,
		1, 0, 3, 0, 1, 0,
		1, 0, 4, 0, 0, 0
	]);

	// AFB has same layout but LDAFB = 2*kl+ku+1 = 4. Top kl rows are fill-in (unused

	// For U; the routine reads the top ku+1 = 2 rows of column j from AFB to get U[*,j]).

	// Wait — re-read: the routine does `cabs1( AFBv, oAF + ((kd+i-j)*sf1) + (j*sf2) )`

	// With kd=ku, same as AB. So AFB uses same indexing — but typically zgbtrf stores

	// L below row kl+ku, so for the U scan we just need rows 0..kd.

	// For our identity test, set AFB == AB but use LDAFB=4 (extra padding row at bottom).
	const LDAFB = 4;
	const AFB = new Complex128Array([
		0, 0, 2, 0, 1, 0, 0, 0,
		1, 0, 3, 0, 1, 0, 0, 0,
		1, 0, 4, 0, 0, 0, 0, 0
	]);
	const r = zla_gbrpvgrw( N, 1, 1, N, AB, 1, LDAB, 0, AFB, 1, LDAFB, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gbrpvgrw: tridiagonal with U-factor growth', function t() {
	// Same A as above; AFB with U[0,0] = 10 (growth) -> col 0 ratio 2/10 = 0.2
	const N = 3;
	const LDAB = 3;
	const AB = new Complex128Array([
		0, 0, 2, 0, 1, 0,
		1, 0, 3, 0, 1, 0,
		1, 0, 4, 0, 0, 0
	]);
	const LDAFB = 4;
	const AFB = new Complex128Array([
		0, 0, 10, 0, 1, 0, 0, 0,
		1, 0, 3, 0, 1, 0, 0, 0,
		1, 0, 4, 0, 0, 0, 0, 0
	]);
	const r = zla_gbrpvgrw( N, 1, 1, N, AB, 1, LDAB, 0, AFB, 1, LDAFB, 0 );
	approxEqual( r, 0.2, 1e-12, 'rpvgrw' );
});

test( 'zla_gbrpvgrw: wider band (kl=2, ku=1)', function t() {
	// 4x4 with kl=2, ku=1. LDAB = kl+ku+1 = 4.
	// Kd = ku = 1, so for col j: row r = kd+i-j corresponds to A[i,j]; valid r in [0, kl+ku].
	// Test: identity-like A, AFB equal -> ratio 1.
	const N = 4;
	const LDAB = 4;

	// Use diagonal-only A (other band entries zero) — easiest.
	const AB = new Complex128Array( 2 * LDAB * N );
	const AFB = new Complex128Array( 2 * LDAB * N );
	let i;

	// Place diagonal entries A[j,j] at row kd=1, column j.
	for ( i = 0; i < N; i += 1 ) {
		AB[ 2 * ( 1 + ( i * LDAB ) ) ] = i + 1; // 1, 2, 3, 4
		AFB[ 2 * ( 1 + ( i * LDAB ) ) ] = i + 1;
	}
	const r = zla_gbrpvgrw( N, 2, 1, N, AB, 1, LDAB, 0, AFB, 1, LDAFB( LDAB ), 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );

	function LDAFB( v ) {
		return v;
	}
});

test( 'zla_gbrpvgrw: ncols < N processes subset', function t() {
	// 3x3 diagonal, only first 2 cols processed.
	const N = 3;
	const AB = new Complex128Array( [ 1, 0, 1, 0, 1, 0 ] );
	const AFB = new Complex128Array( [ 1, 0, 1, 0, 9, 0 ] ); // col 2 differs
	const r = zla_gbrpvgrw( N, 0, 0, 2, AB, 1, 1, 0, AFB, 1, 1, 0 );

	// Cols 0, 1 ratio 1; col 2 not consulted -> result 1
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gbrpvgrw: complex CABS1 contributions', function t() {
	// 1x1 with complex value: A=1+1i (CABS1=2), AFB=3+4i (CABS1=7) -> 2/7
	const AB = new Complex128Array( [ 1, 1 ] );
	const AFB = new Complex128Array( [ 3, 4 ] );
	const r = zla_gbrpvgrw( 1, 0, 0, 1, AB, 1, 1, 0, AFB, 1, 1, 0 );
	approxEqual( r, 2.0 / 7.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gbrpvgrw: respects nonzero offsets', function t() {
	// 2x2 diagonal (kl=ku=0), with leading padding of 1 complex element.
	const AB = new Complex128Array( [ 99, 99, 3, 0, 4, 0 ] );
	const AFB = new Complex128Array( [ 99, 99, 6, 0, 4, 0 ] ); // col 0 grows by 2
	const r = zla_gbrpvgrw( 2, 0, 0, 2, AB, 1, 1, 1, AFB, 1, 1, 1 );
	approxEqual( r, 0.5, 1e-12, 'rpvgrw' );
});

test( 'zla_gbrpvgrw: range max(j-ku,0) clamps at 0 for early columns', function t() {
	// 4x4 with kl=1, ku=2. LDAB = kl+ku+1 = 4. Tests j-ku < 0 branch.
	const N = 4;
	const LDAB = 4;
	const AB = new Complex128Array( 2 * LDAB * N );
	const AFB = new Complex128Array( 2 * LDAB * N );
	let i;

	// Diagonal at row kd=2 in each col.
	for ( i = 0; i < N; i += 1 ) {
		AB[ 2 * ( 2 + ( i * LDAB ) ) ] = i + 1;
		AFB[ 2 * ( 2 + ( i * LDAB ) ) ] = i + 1;
	}
	const r = zla_gbrpvgrw( N, 1, 2, N, AB, 1, LDAB, 0, AFB, 1, LDAB, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gbrpvgrw: range min(j+kl+1,N) clamps at N for last columns', function t() {
	// 3x3 tridiag (kl=1, ku=1) -- already covered, but explicitly verify: when j=N-1=2,
	// The inner loop runs i in [max(2-1,0), min(2+1+1, 3)) = [1, 3).
	const N = 3;
	const LDAB = 3;
	const LDAFB = 4;
	const AB = new Complex128Array([
		0, 0, 1, 0, 0, 0,
		0, 0, 1, 0, 0, 0,
		0, 0, 1, 0, 0, 0
	]);
	const AFB = new Complex128Array([
		0, 0, 1, 0, 0, 0, 0, 0,
		0, 0, 1, 0, 0, 0, 0, 0,
		0, 0, 1, 0, 0, 0, 0, 0
	]);
	const r = zla_gbrpvgrw( N, 1, 1, N, AB, 1, LDAB, 0, AFB, 1, LDAFB, 0 );
	approxEqual( r, 1.0, 1e-12, 'rpvgrw' );
});

test( 'zla_gbrpvgrw: reference fixture cases (test_zla_gbrpvgrw.f90)', function t() {
	const cases = [
		{
			'fx': noGrowth, 'N': 3, 'kl': 0, 'ku': 0, 'ncols': 3, 'LDAB': 1, 'LDAFB': 1,
			'AB': [ [ 1, 1, 5, 0 ], [ 1, 2, 3, 0 ], [ 1, 3, 7, 0 ] ],
			'AFB': [ [ 1, 1, 5, 0 ], [ 1, 2, 3, 0 ], [ 1, 3, 7, 0 ] ]
		},
		{
			'fx': ncolsZero, 'N': 3, 'kl': 0, 'ku': 0, 'ncols': 0, 'LDAB': 1, 'LDAFB': 1,
			'AB': [ [ 1, 1, 5, 0 ] ],
			'AFB': [ [ 1, 1, 5, 0 ] ]
		},
		{
			'fx': singleElementGrowth, 'N': 1, 'kl': 0, 'ku': 0, 'ncols': 1, 'LDAB': 1, 'LDAFB': 1,
			'AB': [ [ 1, 1, 3, 4 ] ],
			'AFB': [ [ 1, 1, 6, 2 ] ]
		},
		{
			'fx': growthFactor, 'N': 3, 'kl': 0, 'ku': 0, 'ncols': 3, 'LDAB': 1, 'LDAFB': 1,
			'AB': [ [ 1, 1, 2, 1 ], [ 1, 2, 3, 0 ], [ 1, 3, 1, 1 ] ],
			'AFB': [ [ 1, 1, 4, 2 ], [ 1, 2, 3, 0 ], [ 1, 3, 5, 3 ] ]
		},
		{
			'fx': zeroUmax, 'N': 3, 'kl': 0, 'ku': 0, 'ncols': 3, 'LDAB': 1, 'LDAFB': 1,
			'AB': [ [ 1, 1, 5, 1 ], [ 1, 2, 3, 2 ], [ 1, 3, 4, 0 ] ],
			'AFB': [ [ 1, 1, 5, 1 ], [ 1, 2, 0, 0 ], [ 1, 3, 8, 0 ] ]
		},
		{
			'fx': tridiagonal, 'N': 4, 'kl': 1, 'ku': 1, 'ncols': 4, 'LDAB': 3, 'LDAFB': 4,
			'AB': [
				[ 2, 1, 4, 1 ], [ 3, 1, 1, 0 ],
				[ 1, 2, 2, 0 ], [ 2, 2, 5, 2 ], [ 3, 2, 3, 1 ],
				[ 1, 3, 1, 1 ], [ 2, 3, 6, 0 ], [ 3, 3, 2, 0 ],
				[ 1, 4, 4, 0 ], [ 2, 4, 3, 1 ]
			],
			'AFB': [
				[ 2, 1, 4, 1 ],
				[ 1, 2, 2, 0 ], [ 2, 2, 10, 3 ],
				[ 1, 3, 1, 1 ], [ 2, 3, 6, 0 ],
				[ 1, 4, 4, 0 ], [ 2, 4, 7, 2 ]
			]
		},
		{
			'fx': ncolsLessThanN, 'N': 4, 'kl': 0, 'ku': 0, 'ncols': 2, 'LDAB': 1, 'LDAFB': 1,
			'AB': [ [ 1, 1, 3, 1 ], [ 1, 2, 4, 0 ], [ 1, 3, 1, 0 ], [ 1, 4, 2, 0 ] ],
			'AFB': [ [ 1, 1, 6, 2 ], [ 1, 2, 4, 0 ], [ 1, 3, 100, 0 ], [ 1, 4, 100, 0 ] ]
		},
		{
			'fx': widerBand, 'N': 5, 'kl': 2, 'ku': 2, 'ncols': 5, 'LDAB': 5, 'LDAFB': 7,
			'AB': [
				[ 3, 1, 8, 0 ], [ 4, 1, 2, 0 ], [ 5, 1, 1, 0 ],
				[ 2, 2, 3, 0 ], [ 3, 2, 7, 1 ], [ 4, 2, 4, 0 ], [ 5, 2, 1, 0 ],
				[ 1, 3, 1, 0 ], [ 2, 3, 2, 0 ], [ 3, 3, 9, 0 ], [ 4, 3, 3, 0 ], [ 5, 3, 2, 0 ],
				[ 1, 4, 5, 0 ], [ 2, 4, 1, 0 ], [ 3, 4, 6, 0 ], [ 4, 4, 4, 0 ],
				[ 1, 5, 2, 0 ], [ 2, 5, 3, 0 ], [ 3, 5, 5, 0 ]
			],
			'AFB': [
				[ 3, 1, 8, 0 ],
				[ 2, 2, 3, 0 ], [ 3, 2, 14, 0 ],
				[ 1, 3, 1, 0 ], [ 2, 3, 2, 0 ], [ 3, 3, 9, 0 ],
				[ 1, 4, 5, 0 ], [ 2, 4, 1, 0 ], [ 3, 4, 12, 0 ],
				[ 1, 5, 2, 0 ], [ 2, 5, 3, 0 ], [ 3, 5, 10, 0 ]
			]
		},
		{
			'fx': complexValues, 'N': 3, 'kl': 1, 'ku': 1, 'ncols': 3, 'LDAB': 3, 'LDAFB': 4,
			'AB': [
				[ 2, 1, 3, -4 ], [ 3, 1, 1, 2 ],
				[ 1, 2, -2, 1 ], [ 2, 2, 5, -3 ], [ 3, 2, 0, 6 ],
				[ 1, 3, 4, -1 ], [ 2, 3, -2, -3 ]
			],
			'AFB': [
				[ 2, 1, 3, -4 ],
				[ 1, 2, -2, 1 ], [ 2, 2, 10, -5 ],
				[ 1, 3, 4, -1 ], [ 2, 3, -2, -8 ]
			]
		}
	];
	let AFB;
	let AB;
	let c;
	let r;
	let i;
	for ( i = 0; i < cases.length; i++ ) {
		c = cases[ i ];
		AB = band( c.LDAB, c.N, c.AB );
		AFB = band( c.LDAFB, c.N, c.AFB );
		r = zla_gbrpvgrw( c.N, c.kl, c.ku, c.ncols, AB, 1, c.LDAB, 0, AFB, 1, c.LDAFB, 0 );
		approxEqual( r, c.fx.result, 1e-14, c.fx.name );
	}
});
