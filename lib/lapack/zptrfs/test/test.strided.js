// MODULES //

import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import zptrfs from './../lib/strided.js';
import zpttrf from '../../zpttrf/lib/base.js';
import zpttrs from '../../zpttrs/lib/base.js';

// FIXTURES //

import upper_n5_nrhs1 from './fixtures/upper_n5_nrhs1.json' with { type: 'json' };
import lower_n5_nrhs1 from './fixtures/lower_n5_nrhs1.json' with { type: 'json' };
import upper_n4_nrhs2 from './fixtures/upper_n4_nrhs2.json' with { type: 'json' };
import n_eq_1 from './fixtures/n_eq_1.json' with { type: 'json' };

// FUNCTIONS //

function assertClose( actual, expected, tol, msg ) {
	const relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
	assert.ok( relErr <= tol, msg + ': expected ' + expected + ', got ' + actual );
}

function assertArrayClose( actual, expected, tol, msg ) {
	let scale;
	let i;
	assert.equal( actual.length, expected.length, msg + ': length mismatch' );
	// Normwise: entries at rounding level (mathematically zero) differ from
	// the reference by rounding, which only the array's scale can judge
	// (tickets 0133, 0145).
	scale = 0.0;
	for ( i = 0; i < expected.length; i++ ) {
		scale = Math.max( scale, Math.abs( expected[ i ] ) );
	}
	if ( scale === 0.0 ) {
		scale = 1.0;
	}
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( actual[ i ] - expected[ i ] ) / scale <= tol, msg + '[' + i + ']: expected ' + expected[ i ] + ', got ' + actual[ i ] ); // eslint-disable-line max-len
	}
}

/**
* Helper: compute b = A*x_true for Hermitian tridiag with UPLO='U'.
* A(i,i) = d(i), A(i,i+1) = e(i), A(i+1,i) = conj(e(i)).
* Returns interleaved Float64 array of b.
*/
function hermTridiagMatvecUpper( d, eInterleaved, xInterleaved, n ) {
	const b = new Float64Array( 2 * n );
	let i, er, ei, xr, xi, cxr, cxi, exr, exi;
	for ( i = 0; i < n; i++ ) {
		// D(i)*X(i)
		b[ 2 * i ] = d[ i ] * xInterleaved[ 2 * i ];
		b[ 2 * i + 1 ] = d[ i ] * xInterleaved[ 2 * i + 1 ];

		if ( i > 0 ) {
			// conj(E(i-1))*X(i-1)
			er = eInterleaved[ 2 * ( i - 1 ) ];
			ei = eInterleaved[ 2 * ( i - 1 ) + 1 ];
			xr = xInterleaved[ 2 * ( i - 1 ) ];
			xi = xInterleaved[ 2 * ( i - 1 ) + 1 ];
			cxr = er * xr + ei * xi; // conj(e)*x
			cxi = er * xi - ei * xr;
			b[ 2 * i ] += cxr;
			b[ 2 * i + 1 ] += cxi;
		}
		if ( i < n - 1 ) {
			// E(i)*X(i+1)
			er = eInterleaved[ 2 * i ];
			ei = eInterleaved[ 2 * i + 1 ];
			xr = xInterleaved[ 2 * ( i + 1 ) ];
			xi = xInterleaved[ 2 * ( i + 1 ) + 1 ];
			exr = er * xr - ei * xi;
			exi = er * xi + ei * xr;
			b[ 2 * i ] += exr;
			b[ 2 * i + 1 ] += exi;
		}
	}
	return b;
}

/**
* Asserts that FERR is a small, valid forward error bound: `max_i |x(i)-xt(i)| / max_i |x(i)| <= FERR` (CABS1 magnitudes).
*
* @private
* @param {number} ferr - computed forward error bound
* @param {Float64Array} x - refined solution (interleaved)
* @param {Float64Array} xt - true solution (interleaved)
* @param {integer} n - number of elements
*/
function assertForwardErrorBound( ferr, x, xt, n ) {
	let xnorm = 0.0;
	let err = 0.0;
	let i;
	for ( i = 0; i < n; i++ ) {
		err = Math.max( err, Math.abs( x[ 2 * i ] - xt[ 2 * i ] ) + Math.abs( x[ ( 2 * i ) + 1 ] - xt[ ( 2 * i ) + 1 ] ) );
		xnorm = Math.max( xnorm, Math.abs( x[ 2 * i ] ) + Math.abs( x[ ( 2 * i ) + 1 ] ) );
	}
	assert.ok( ferr >= err / xnorm, 'ferr bounds the true error: ' + ferr + ' >= ' + ( err / xnorm ) );
	assert.ok( ferr < 1e-12, 'ferr is small: ' + ferr );
}

/**
* Asserts that FERR agrees with the reference Fortran FERR to 10% (relative).
*
* @private
* @param {Float64Array} ferr - computed forward error bounds
* @param {Array} expected - reference FERR from the Fortran fixture
* @param {string} msg - message prefix
*/
function assertFerrMatchesReference( ferr, expected, msg ) {
	// FERR is computed from the residual, whose rounding noise differs between
	// the JS and gfortran (0.3% to 5% on these fixtures), so it is not
	// bit-exact. A wrong
	// norm(inv(A)) estimate moves it by tens of percent (an `i + 1` -> `i` slip
	// in the backward solve gives 28%).
	let i;
	for ( i = 0; i < expected.length; i++ ) {
		assert.ok( Math.abs( ferr[ i ] - expected[ i ] ) <= 0.1 * expected[ i ], msg + '[' + i + ']: ' + ferr[ i ] + ' vs reference ' + expected[ i ] ); // eslint-disable-line max-len
	}
}


// TESTS //

test( 'zptrfs: upper_n5_nrhs1', function t() {
	const tc = upper_n5_nrhs1;
	const n = 5;
	const nrhs = 1;

	const d = new Float64Array( [ 4, 3, 2, 5, 4 ] );
	const eData = new Float64Array( [ 0.5, 0.1, -0.3, 0.2, 0.4, -0.1, -0.2, 0.3 ] );
	const e = new Complex128Array( eData.buffer );

	// x_true = (1+i, 2-i, 3+0.5i, -1+2i, 0.5-0.5i)
	const xt = new Float64Array( [ 1, 1, 2, -1, 3, 0.5, -1, 2, 0.5, -0.5 ] );
	const bData = hermTridiagMatvecUpper( d, eData, xt, n );
	const b = new Complex128Array( bData.buffer );

	// Factor
	const df = new Float64Array( d );
	const efData = new Float64Array( eData );
	const ef = new Complex128Array( efData.buffer );
	zpttrf( n, df, 1, 0, ef, 1, 0 );

	// Solve
	const xData = new Float64Array( bData );
	const x = new Complex128Array( xData.buffer );
	zpttrs( 'upper', n, nrhs, df, 1, 0, ef, 1, 0, x, 1, n, 0 );

	// Perturb
	xData[ 0 ] += 1e-10;
	xData[ 1 ] -= 1e-10;
	xData[ 4 ] -= 1e-10;
	xData[ 5 ] += 1e-10;

	const ferr = new Float64Array( nrhs );
	const berr = new Float64Array( nrhs );
	const work = new Complex128Array( n );
	const rwork = new Float64Array( n );

	const info = zptrfs( 'upper', n, nrhs, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, n, 0, x, 1, n, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 );

	assert.equal( info, 0, 'info' );
	assertArrayClose( Array.from( xData ), tc.x, 1e-12, 'x' );
	assert.ok( berr[ 0 ] < 1e-13, 'berr is small: ' + berr[ 0 ] );
	assertForwardErrorBound( ferr[ 0 ], xData, xt, n );
	assertFerrMatchesReference( ferr, tc.ferr, 'ferr' );
});

test( 'zptrfs: lower_n5_nrhs1', function t() {
	const tc = lower_n5_nrhs1;
	const n = 5;
	const nrhs = 1;

	const d = new Float64Array( [ 4, 3, 2, 5, 4 ] );
	const eData = new Float64Array( [ 0.5, 0.1, -0.3, 0.2, 0.4, -0.1, -0.2, 0.3 ] );
	const e = new Complex128Array( eData.buffer );

	// Compute b using UPPER convention (matching Fortran test)
	const xt = new Float64Array( [ 1, 1, 2, -1, 3, 0.5, -1, 2, 0.5, -0.5 ] );
	const bData = hermTridiagMatvecUpper( d, eData, xt, n );
	const b = new Complex128Array( bData.buffer );

	// Factor (zpttrf always does L*D*L^H, independent of UPLO)
	const df = new Float64Array( d );
	const efData = new Float64Array( eData );
	const ef = new Complex128Array( efData.buffer );
	zpttrf( n, df, 1, 0, ef, 1, 0 );

	// Solve with UPLO='L' — zpttrs interprets EF differently, giving a different x
	const xData = new Float64Array( bData );
	const x = new Complex128Array( xData.buffer );
	zpttrs( 'lower', n, nrhs, df, 1, 0, ef, 1, 0, x, 1, n, 0 );

	// Perturb
	xData[ 2 ] += 1e-10;
	xData[ 3 ] += 1e-10;
	xData[ 6 ] -= 1e-10;
	xData[ 7 ] += 1e-10;

	const ferr = new Float64Array( nrhs );
	const berr = new Float64Array( nrhs );
	const work = new Complex128Array( n );
	const rwork = new Float64Array( n );

	const info = zptrfs( 'lower', n, nrhs, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, n, 0, x, 1, n, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 );

	assert.equal( info, 0, 'info' );
	// Lower path: the matrix A_lower differs from A_upper when E has nonzero imag parts.
	// The fixture captures the refined x for this specific setup.
	assertArrayClose( Array.from( xData ), tc.x, 1e-12, 'x' );
	assert.ok( berr[ 0 ] < 1e-13, 'berr is small: ' + berr[ 0 ] );
	assert.ok( ferr[ 0 ] > 0.0 && ferr[ 0 ] < 1e-12, 'ferr is small: ' + ferr[ 0 ] );
	assertFerrMatchesReference( ferr, tc.ferr, 'ferr' );
});

test( 'zptrfs: upper_n4_nrhs2', function t() {
	const tc = upper_n4_nrhs2;
	const n = 4;
	const nrhs = 2;

	const d = new Float64Array( [ 5, 4, 3, 6 ] );
	const eData = new Float64Array( [ 1, 0.5, -0.5, 0.3, 0.2, -0.4 ] );
	const e = new Complex128Array( eData.buffer );

	// x_true col1 = (1, 2i, -1+i, 3), col2 = (i, 1-i, 2, -1+0.5i)
	const xt1 = new Float64Array( [ 1, 0, 0, 2, -1, 1, 3, 0 ] );
	const xt2 = new Float64Array( [ 0, 1, 1, -1, 2, 0, -1, 0.5 ] );

	const b1 = hermTridiagMatvecUpper( d, eData, xt1, n );
	const b2 = hermTridiagMatvecUpper( d, eData, xt2, n );

	// Column-major layout: col1 then col2
	const bData = new Float64Array( 2 * n * nrhs );
	const xData = new Float64Array( 2 * n * nrhs );
	let i;
	for ( i = 0; i < 2 * n; i++ ) {
		bData[ i ] = b1[ i ];
		bData[ 2 * n + i ] = b2[ i ];
	}

	const b = new Complex128Array( bData.buffer );
	const df = new Float64Array( d );
	const efData = new Float64Array( eData );
	const ef = new Complex128Array( efData.buffer );
	zpttrf( n, df, 1, 0, ef, 1, 0 );

	for ( i = 0; i < bData.length; i++ ) {
		xData[ i ] = bData[ i ];
	}
	const x = new Complex128Array( xData.buffer );
	zpttrs( 'upper', n, nrhs, df, 1, 0, ef, 1, 0, x, 1, n, 0 );

	// Perturb
	xData[ 0 ] += 1e-10;
	xData[ 2 * n + 1 ] -= 1e-10;

	const ferr = new Float64Array( nrhs );
	const berr = new Float64Array( nrhs );
	const work = new Complex128Array( n );
	const rwork = new Float64Array( n );

	const info = zptrfs( 'upper', n, nrhs, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, n, 0, x, 1, n, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 );

	assert.equal( info, 0, 'info' );
	assertArrayClose( Array.from( xData ), tc.x, 1e-12, 'x' );
	assert.ok( berr[ 0 ] < 1e-13, 'berr[0] is small: ' + berr[ 0 ] );
	assert.ok( berr[ 1 ] < 1e-13, 'berr[1] is small: ' + berr[ 1 ] );
	assertFerrMatchesReference( ferr, tc.ferr, 'ferr' );
});

test( 'zptrfs: n_eq_1', function t() {
	const tc = n_eq_1;
	const n = 1;
	const nrhs = 1;

	const d = new Float64Array( [ 3 ] );
	const e = new Complex128Array( 0 );

	const bData = new Float64Array( [ 9, 6 ] );
	const b = new Complex128Array( bData.buffer );

	const df = new Float64Array( d );
	const ef = new Complex128Array( 0 );
	zpttrf( n, df, 1, 0, ef, 1, 0 );

	const xData = new Float64Array( bData );
	const x = new Complex128Array( xData.buffer );
	zpttrs( 'upper', n, nrhs, df, 1, 0, ef, 1, 0, x, 1, 1, 0 );

	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Complex128Array( n );
	const rwork = new Float64Array( n );

	const info = zptrfs( 'upper', n, nrhs, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 1, 0, x, 1, 1, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 );

	assert.equal( info, 0, 'info' );
	assertArrayClose( Array.from( xData ), tc.x, 1e-14, 'x' );
	assert.equal( berr[ 0 ], 0.0, 'berr is zero for exact solve' );
});

test( 'zptrfs: n_eq_1 lower', function t() {
	const n = 1;
	const nrhs = 1;

	const d = new Float64Array( [ 3 ] );
	const e = new Complex128Array( 0 );

	const bData = new Float64Array( [ 9, 6 ] );
	const b = new Complex128Array( bData.buffer );

	const df = new Float64Array( d );
	const ef = new Complex128Array( 0 );
	zpttrf( n, df, 1, 0, ef, 1, 0 );

	const xData = new Float64Array( bData );
	const x = new Complex128Array( xData.buffer );
	zpttrs( 'lower', n, nrhs, df, 1, 0, ef, 1, 0, x, 1, 1, 0 );

	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Complex128Array( n );
	const rwork = new Float64Array( n );

	const info = zptrfs( 'lower', n, nrhs, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 1, 0, x, 1, 1, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 );

	assert.equal( info, 0, 'info' );
	assertClose( xData[ 0 ], 3.0, 1e-14, 'x re' );
	assertClose( xData[ 1 ], 2.0, 1e-14, 'x im' );
	assert.equal( berr[ 0 ], 0.0, 'berr is zero for exact solve' );
});

test( 'zptrfs: n_eq_0', function t() {
	const d = new Float64Array( 0 );
	const e = new Complex128Array( 0 );
	const df = new Float64Array( 0 );
	const ef = new Complex128Array( 0 );
	const b = new Complex128Array( 0 );
	const x = new Complex128Array( 0 );
	const ferr = new Float64Array( 1 );
	const berr = new Float64Array( 1 );
	const work = new Complex128Array( 0 );
	const rwork = new Float64Array( 0 );

	const info = zptrfs( 'upper', 0, 1, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 1, 0, x, 1, 1, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 );

	assert.equal( info, 0, 'info' );
	assert.equal( ferr[ 0 ], 0.0, 'ferr zeroed' );
	assert.equal( berr[ 0 ], 0.0, 'berr zeroed' );
});

test( 'zptrfs: nrhs_eq_0', function t() {
	const d = new Float64Array( [ 4, 3, 2, 5, 4 ] );
	const eData = new Float64Array( [ 0.5, 0.1, -0.3, 0.2, 0.4, -0.1, -0.2, 0.3 ] );
	const e = new Complex128Array( eData.buffer );
	const df = new Float64Array( d );
	const efData = new Float64Array( eData );
	const ef = new Complex128Array( efData.buffer );
	const b = new Complex128Array( 5 );
	const x = new Complex128Array( 5 );
	const ferr = new Float64Array( 0 );
	const berr = new Float64Array( 0 );
	const work = new Complex128Array( 5 );
	const rwork = new Float64Array( 5 );

	const info = zptrfs( 'upper', 5, 0, d, 1, 0, e, 1, 0, df, 1, 0, ef, 1, 0, b, 1, 5, 0, x, 1, 5, 0, ferr, 1, 0, berr, 1, 0, work, 1, 0, rwork, 1, 0 );

	assert.equal( info, 0, 'info' );
});

test( 'zptrfs: right-hand side scaled by 2^-600 and 2^600 scales X exactly, FERR/BERR unchanged (ticket 0142)', function t() {
	const d = new Float64Array( [ 4, 3, 2, 5, 4 ] );
	const eData = new Float64Array( [ 0.5, 0.1, -0.3, 0.2, 0.4, -0.1, -0.2, 0.3 ] );
	const xt = new Float64Array( [ 1, 1, 2, -1, 3, 0.5, -1, 2, 0.5, -0.5 ] );
	const b0 = hermTridiagMatvecUpper( d, eData, xt, 5 );
	const ref = run( 1.0 );
	let out;
	let s;
	let i;

	assert.ok( ref.ferr > 0.0, 'reference ferr is positive' );
	for ( s of [ Math.pow( 2, -600 ), Math.pow( 2, 600 ) ] ) {
		out = run( s );
		assert.strictEqual( out.info, ref.info, 'info' );
		for ( i = 0; i < ref.x.length; i++ ) {
			assert.strictEqual( out.x[ i ], ref.x[ i ] * s, 'x[' + i + ']' );
		}
		assert.strictEqual( out.ferr, ref.ferr, 'ferr' );
		assert.strictEqual( out.berr, ref.berr, 'berr' );
	}

	/**
	* Refines a perturbed solution of A*X = s*B.
	*
	* @private
	* @param {number} scale - exact power-of-two scale applied to B
	* @returns {Object} results
	*/
	function run( scale ) {
		const df = new Float64Array( d );
		const ef = new Complex128Array( new Float64Array( eData ).buffer );
		const bData = new Float64Array( b0.length );
		let k;
		for ( k = 0; k < b0.length; k++ ) {
			bData[ k ] = b0[ k ] * scale;
		}
		const b = new Complex128Array( bData.buffer );
		zpttrf( 5, df, 1, 0, ef, 1, 0 );
		const xData = new Float64Array( bData );
		const x = new Complex128Array( xData.buffer );
		zpttrs( 'upper', 5, 1, df, 1, 0, ef, 1, 0, x, 1, 5, 0 );
		xData[ 0 ] += 1e-10 * scale;
		xData[ 5 ] -= 1e-10 * scale;
		const ferr = new Float64Array( 1 );
		const berr = new Float64Array( 1 );
		const info = zptrfs( 'upper', 5, 1, d, 1, 0, new Complex128Array( new Float64Array( eData ).buffer ), 1, 0, df, 1, 0, ef, 1, 0, b, 1, 5, 0, x, 1, 5, 0, ferr, 1, 0, berr, 1, 0, new Complex128Array( 5 ), 1, 0, new Float64Array( 5 ), 1, 0 );
		return { 'info': info, 'x': xData, 'ferr': ferr[ 0 ], 'berr': berr[ 0 ] };
	}

});
