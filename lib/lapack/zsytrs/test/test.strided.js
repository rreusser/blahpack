import test from 'node:test';
import assert from 'node:assert/strict';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret } from '../../../util.js';
import zsytrf from '../../zsytrf/lib/base.js';
import zsytrs from '../lib/strided.js';
import upper_4x4_1rhs from './fixtures/upper_4x4_1rhs.json' with { type: 'json' };
import lower_4x4_2rhs from './fixtures/lower_4x4_2rhs.json' with { type: 'json' };
import n0 from './fixtures/n0.json' with { type: 'json' };
import n1 from './fixtures/n1.json' with { type: 'json' };
import lower_6x6 from './fixtures/lower_6x6.json' with { type: 'json' };
function assertClose(a, e, t) { for (let i=0; i<e.length; i++) { if (!(Math.abs(a[i]-e[i]) <= t*(1+Math.abs(e[i])))) { assert.fail('at '+i+': '+a[i]+' vs '+e[i]); } } }
function zsymv(uplo, n, LDA, A, x, y) { const Av=reinterpret(A, 0); const xv=reinterpret(x, 0); const yv=reinterpret(y, 0); const sa=2*LDA; for (let i=0; i<n; i++) { let rr=0; let ri=0; for (let j=0; j<n; j++) { let ar; let ai; if (uplo === 'upper') { if (i<=j) { ar=Av[2*i+sa*j]; ai=Av[2*i+sa*j+1]; } else { ar=Av[2*j+sa*i]; ai=Av[2*j+sa*i+1]; } } else if (i>=j) { ar=Av[2*i+sa*j]; ai=Av[2*i+sa*j+1]; } else { ar=Av[2*j+sa*i]; ai=Av[2*j+sa*i+1]; }rr+=ar*xv[2*j]-ai*xv[2*j+1]; ri+=ar*xv[2*j+1]+ai*xv[2*j]; }yv[2*i]=rr; yv[2*i+1]=ri; } }
function roundTrip(uplo, n, nrhs, entries, b_orig) { const LDA=n; const A=new Complex128Array(LDA*n); const Ac=new Complex128Array(LDA*n); const Av=reinterpret(A, 0); const Acv=reinterpret(Ac, 0); for (let k=0; k<entries.length; k++) { const e=entries[k]; const idx=2*e[0]+2*LDA*e[1]; Av[idx]=e[2]; Av[idx+1]=e[3]; Acv[idx]=e[2]; Acv[idx+1]=e[3]; } const B=new Complex128Array(LDA*nrhs); const Bv=reinterpret(B, 0); for (let ii=0; ii<b_orig.length; ii++) { Bv[ii]=b_orig[ii]; } const IPIV=new Int32Array(n); assert.equal(zsytrf(uplo, n, A, 1, LDA, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, n * 32 ) ), 1, 0), 0); assert.equal(zsytrs(uplo, n, nrhs, A, 1, LDA, 0, IPIV, 1, 0, B, 1, LDA, 0), 0); for (let rr=0; rr<nrhs; rr++) { const x1=new Complex128Array(n); const Ax=new Complex128Array(n); const x1v=reinterpret(x1, 0); for (let jj=0; jj<2*n; jj++) { x1v[jj]=Bv[jj+rr*2*LDA]; }zsymv(uplo, n, LDA, Ac, x1, Ax); assertClose(Array.from(reinterpret(Ax, 0)), b_orig.slice(rr*2*n, (rr+1)*2*n), 1e-10); } }
test('zsytrs: upper 4x4', function t() { roundTrip('upper', 4, 1, [[0, 0, 2, 1], [0, 1, 1, 2], [0, 2, 3, -1], [0, 3, 0.5, 0.5], [1, 1, 5, -1], [1, 2, 2, 1], [1, 3, 1, -2], [2, 2, 4, 2], [2, 3, 3, 0], [3, 3, 6, -3]], [1, 0, 0, 1, 1, -1, 2, 0.5]); });
test('zsytrs: lower 4x4 2rhs', function t() { roundTrip('lower', 4, 2, [[0, 0, 2, 1], [1, 0, 1, 2], [1, 1, 5, -1], [2, 0, 3, -1], [2, 1, 2, 1], [2, 2, 4, 2], [3, 0, 0.5, 0.5], [3, 1, 1, -2], [3, 2, 3, 0], [3, 3, 6, -3]], [1, 0, 0, 1, 1, -1, 2, 0.5, 0.5, -0.5, 1, 1, -1, 0, 0, 2]); });
test('zsytrs: N=0', function t() { assert.equal(zsytrs('upper', 0, 1, new Complex128Array(1), 1, 1, 0, new Int32Array(1), 1, 0, new Complex128Array(1), 1, 1, 0), 0); });
test('zsytrs: N=1', function t() { const A=new Complex128Array(1); const Av=reinterpret(A, 0); Av[0]=3; Av[1]=2; const B=new Complex128Array(1); const Bv=reinterpret(B, 0); Bv[0]=1; Bv[1]=1; const IPIV=new Int32Array(1); zsytrf('upper', 1, A, 1, 1, 0, IPIV, 1, 0, new Complex128Array( Math.max( 1, 1 * 32 ) ), 1, 0); zsytrs('upper', 1, 1, A, 1, 1, 0, IPIV, 1, 0, B, 1, 1, 0); assertClose(Array.from(Bv), [5/13, 1/13], 1e-14); });
test('zsytrs: lower 6x6', function t() { roundTrip('lower', 6, 1, [[0, 0, 0.01, 0], [1, 0, 5, 1], [1, 1, 0.02, 0], [2, 0, 1, -1], [2, 1, 2, 1], [2, 2, 8, -2], [3, 0, 0.5, 0.5], [3, 1, 1, -1], [3, 2, 3, 0], [3, 3, 7, 1], [4, 0, 2, 0], [4, 1, 1.5, 0.5], [4, 2, 0, 2], [4, 3, 1, -0.5], [4, 4, 6, 0], [5, 0, 1, 1], [5, 1, 0, 3], [5, 2, 1, 0], [5, 3, 2, 2], [5, 4, 0.5, -1], [5, 5, 5, -1]], [1, 0, 0, 1, 2, -1, 1, 1, -1, 0.5, 0.5, -0.5]); });
test('zsytrs: upper 6x6', function t() { roundTrip('upper', 6, 1, [[0, 0, 5, -1], [0, 1, 0.5, -1], [1, 1, 6, 0], [0, 2, 1, -0.5], [1, 2, 0, 2], [2, 2, 7, 1], [0, 3, 2, 2], [1, 3, 1, 0], [2, 3, 3, 0], [3, 3, 8, -2], [0, 4, 0, 3], [1, 4, 1.5, 0.5], [2, 4, 2, 1], [3, 4, 1, -1], [4, 4, 0.02, 0], [0, 5, 1, 1], [1, 5, 2, 0], [2, 5, 1, -1], [3, 5, 0.5, 0.5], [4, 5, 5, 1], [5, 5, 0.01, 0]], [1, 0, 0, 1, 2, -1, 1, 1, -1, 0.5, 0.5, -0.5]); });


// FIXTURE CASES (test/fortran/test_zsytrs.f90: NMAX = 6 leading dimension for A and B) //

var NMAX = 6;

/**
* Asserts that the first `N` complex rows of each of `nrhs` columns of `B` (leading dimension NMAX) match the fixture's interleaved `x`, to a relative tolerance, and that the padding rows are untouched (zero).
*
* @private
* @param {Float64Array} Bv - interleaved view of B
* @param {Array} x - expected interleaved values (NMAX rows per column)
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} nrhs - number of columns
* @param {number} tol - relative tolerance
*/
function assertSolution( Bv, x, N, nrhs, tol ) {
	var idx;
	var i;
	var j;
	var k;
	for ( j = 0; j < nrhs; j++ ) {
		for ( i = 0; i < NMAX; i++ ) {
			for ( k = 0; k < 2; k++ ) {
				idx = ( 2 * NMAX * j ) + ( 2 * i ) + k;
				if ( i < N ) {
					if ( !( Math.abs( Bv[ idx ] - x[ idx ] ) <= tol * Math.abs( x[ idx ] ) ) ) {
						assert.fail( 'x[' + idx + ']: got ' + Bv[ idx ] + ', expected ' + x[ idx ] );
					}
				} else {
					assert.strictEqual( Bv[ idx ], 0.0, 'padding x[' + idx + '] untouched' );
				}
			}
		}
	}
}

/**
* Factors the matrix given by `entries` (0-based [row, col, re, im]) with zsytrf and solves with zsytrs, leading dimension NMAX.
*
* @private
* @param {string} uplo - triangle
* @param {NonNegativeInteger} N - order
* @param {NonNegativeInteger} nrhs - number of right-hand sides
* @param {Array} entries - matrix entries
* @param {Array} rhs - right-hand side entries [row, col, re, im]
* @returns {Object} info and interleaved view of B
*/
function factorSolve( uplo, N, nrhs, entries, rhs ) {
	var IPIV;
	var info;
	var Av;
	var Bv;
	var A;
	var B;
	var e;
	var k;
	A = new Complex128Array( NMAX * NMAX );
	B = new Complex128Array( NMAX * 3 );
	Av = reinterpret( A, 0 );
	Bv = reinterpret( B, 0 );
	for ( k = 0; k < entries.length; k++ ) {
		e = entries[ k ];
		Av[ ( 2 * e[ 0 ] ) + ( 2 * NMAX * e[ 1 ] ) ] = e[ 2 ];
		Av[ ( 2 * e[ 0 ] ) + ( 2 * NMAX * e[ 1 ] ) + 1 ] = e[ 3 ];
	}
	for ( k = 0; k < rhs.length; k++ ) {
		e = rhs[ k ];
		Bv[ ( 2 * e[ 0 ] ) + ( 2 * NMAX * e[ 1 ] ) ] = e[ 2 ];
		Bv[ ( 2 * e[ 0 ] ) + ( 2 * NMAX * e[ 1 ] ) + 1 ] = e[ 3 ];
	}
	IPIV = new Int32Array( NMAX );
	assert.strictEqual( zsytrf( uplo, N, A, 1, NMAX, 0, IPIV, 1, 0, new Complex128Array( NMAX * 32 ), 1, 0 ), 0 );
	info = zsytrs( uplo, N, nrhs, A, 1, NMAX, 0, IPIV, 1, 0, B, 1, NMAX, 0 );
	return {
		'info': info,
		'Bv': Bv
	};
}

test( 'zsytrs: upper_4x4_1rhs', function t() {
	var tc = upper_4x4_1rhs;
	var r = factorSolve( 'upper', 4, 1, [ [ 0, 0, 2, 1 ], [ 0, 1, 1, 2 ], [ 0, 2, 3, -1 ], [ 0, 3, 0.5, 0.5 ], [ 1, 1, 5, -1 ], [ 1, 2, 2, 1 ], [ 1, 3, 1, -2 ], [ 2, 2, 4, 2 ], [ 2, 3, 3, 0 ], [ 3, 3, 6, -3 ] ], [ [ 0, 0, 1, 0 ], [ 1, 0, 0, 1 ], [ 2, 0, 1, -1 ], [ 3, 0, 2, 0.5 ] ] );
	assert.strictEqual( r.info, tc.info );
	assertSolution( r.Bv, tc.x, 4, 1, 1e-14 );
});

test( 'zsytrs: lower_4x4_2rhs', function t() {
	var tc = lower_4x4_2rhs;
	var r = factorSolve( 'lower', 4, 2, [ [ 0, 0, 2, 1 ], [ 1, 0, 1, 2 ], [ 1, 1, 5, -1 ], [ 2, 0, 3, -1 ], [ 2, 1, 2, 1 ], [ 2, 2, 4, 2 ], [ 3, 0, 0.5, 0.5 ], [ 3, 1, 1, -2 ], [ 3, 2, 3, 0 ], [ 3, 3, 6, -3 ] ], [ [ 0, 0, 1, 0 ], [ 1, 0, 0, 1 ], [ 2, 0, 1, -1 ], [ 3, 0, 2, 0.5 ], [ 0, 1, 0.5, -0.5 ], [ 1, 1, 1, 1 ], [ 2, 1, -1, 0 ], [ 3, 1, 0, 2 ] ] );
	assert.strictEqual( r.info, tc.info );
	assertSolution( r.Bv, tc.x, 4, 2, 1e-14 );
});

test( 'zsytrs: n0', function t() {
	var tc = n0;
	var info = zsytrs( 'upper', 0, 1, new Complex128Array( NMAX * NMAX ), 1, NMAX, 0, new Int32Array( NMAX ), 1, 0, new Complex128Array( NMAX * 3 ), 1, NMAX, 0 );
	assert.strictEqual( info, tc.info );
});

test( 'zsytrs: n1', function t() {
	var tc = n1;
	var r = factorSolve( 'upper', 1, 1, [ [ 0, 0, 3, 2 ] ], [ [ 0, 0, 1, 1 ] ] );
	assert.strictEqual( r.info, tc.info );
	assertSolution( r.Bv, tc.x, 1, 1, 1e-14 );
});

test( 'zsytrs: lower_6x6', function t() {
	var tc = lower_6x6;
	var r = factorSolve( 'lower', 6, 1, [ [ 0, 0, 0.01, 0 ], [ 1, 0, 5, 1 ], [ 1, 1, 0.02, 0 ], [ 2, 0, 1, -1 ], [ 2, 1, 2, 1 ], [ 2, 2, 8, -2 ], [ 3, 0, 0.5, 0.5 ], [ 3, 1, 1, -1 ], [ 3, 2, 3, 0 ], [ 3, 3, 7, 1 ], [ 4, 0, 2, 0 ], [ 4, 1, 1.5, 0.5 ], [ 4, 2, 0, 2 ], [ 4, 3, 1, -0.5 ], [ 4, 4, 6, 0 ], [ 5, 0, 1, 1 ], [ 5, 1, 0, 3 ], [ 5, 2, 1, 0 ], [ 5, 3, 2, 2 ], [ 5, 4, 0.5, -1 ], [ 5, 5, 5, -1 ] ], [ [ 0, 0, 1, 0 ], [ 1, 0, 0, 1 ], [ 2, 0, 2, -1 ], [ 3, 0, 1, 1 ], [ 4, 0, -1, 0.5 ], [ 5, 0, 0.5, -0.5 ] ] );
	assert.strictEqual( r.info, tc.info );
	assertSolution( r.Bv, tc.x, 6, 1, 1e-14 );
});
