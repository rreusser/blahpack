// Bit-identity harness vs gfortran (ticket 0133 audit). Scratch only.
import fs from 'node:fs';
import { rng, mkval, RSCALARS, ZSCALARS, Writer, vlen, buildFortran, runFortran, layouts, placeMatrix, placeVec, bitsEqual, Complex128, Complex128Array } from '../../dgemv/common.mjs';

const SIZES = [];
for ( let i = 0; i <= 33; i++ ) SIZES.push( i );
SIZES.push( ...( process.env.BIG ? [ 64, 129, 300, 513, 600 ] : [ 64, 129 ] ) );
const INCS = [ [ 1, 1 ], [ -1, 2 ], [ 3, -2 ] ];

function scalar( r, cplx ) {
	const u = r();
	if ( cplx === 1 ) {
		return u < 0.6 ? RSCALARS[ Math.floor( r() * RSCALARS.length ) ] : mkval( r ) || 0.3;
	}
	return u < 0.6 ? ZSCALARS[ Math.floor( r() * ZSCALARS.length ) ] : [ mkval( r ), mkval( r ) ];
}

// kind: 'ge' | 'sy'; ops: list of op codes; cplx: 1|2; herm: zhemv diag garbage imag
export function genCases( kind, ops, cplx, seed ) {
	const r = rng( seed );
	const cases = [];
	const allS = cplx === 1 ? RSCALARS.concat( [ 0.3 ] ) : ZSCALARS.concat( [ [ 0.3, -0.7 ] ] );
	const add = ( op, M, N, incx, incy, alpha, beta ) => {
		const lda = Math.max( 1, M ) + Math.floor( r() * 3 );
		const lenx = kind === 'sy' ? N : ( op === 0 ? N : M );
		const leny = kind === 'sy' ? N : ( op === 0 ? M : N );
		const A = new Float64Array( Math.max( 1, lda * N ) * cplx );
		for ( let k = 0; k < A.length; k++ ) A[ k ] = mkval( r );
		if ( kind === 'sy' ) {
			// poison the unreferenced triangle (NaN) so a stray read shows
			for ( let j = 0; j < N; j++ ) for ( let i = 0; i < M; i++ ) {
				if ( ( op === 0 && i > j ) || ( op === 1 && i < j ) ) { const k = ( i + ( j * lda ) ) * cplx; A[ k ] = NaN; if ( cplx === 2 ) A[ k + 1 ] = NaN; }
			}
		}
		const x = new Float64Array( vlen( lenx, incx ) * cplx );
		for ( let k = 0; k < x.length; k++ ) x[ k ] = mkval( r );
		const y = new Float64Array( vlen( leny, incy ) * cplx );
		for ( let k = 0; k < y.length; k++ ) y[ k ] = mkval( r );
		cases.push( { op, M, N, lda, incx, incy, alpha, beta, A, x, y, lenx, leny } );
	};
	for ( const N of SIZES ) {
		const Ms = kind === 'sy' ? [ N, N, N ] : [ N, SIZES[ Math.floor( r() * SIZES.length ) ], SIZES[ Math.floor( r() * SIZES.length ) ] ];
		for ( const M of Ms ) for ( const op of ops ) for ( const [ ix, iy ] of INCS ) {
			add( op, M, N, ix, iy, scalar( r, cplx ), scalar( r, cplx ) );
		}
	}
	// full alpha x beta grid on a few shapes
	const grid = kind === 'sy' ? [ [ 7, 7 ], [ 9, 9 ] ] : [ [ 5, 7 ], [ 7, 5 ], [ 33, 17 ] ];
	for ( const [ M, N ] of grid ) for ( const op of ops ) for ( const a of allS ) for ( const b of allS ) add( op, M, N, 1, 1, a, b );
	return cases;
}

export function writeCases( cases, kind, cplx, file ) {
	const w = new Writer();
	w.i32( [ cases.length ] );
	for ( const c of cases ) {
		if ( kind === 'ge' ) w.i32( [ c.op, c.M, c.N, c.lda, c.incx, c.incy ] );
		else w.i32( [ c.op, c.N, c.lda, c.incx, c.incy ] );
		w.f64( cplx === 1 ? [ c.alpha, c.beta ] : [ ...c.alpha, ...c.beta ] );
		w.f64( c.A ); w.f64( c.x ); w.f64( c.y );
	}
	w.save( file );
}

export function runVariant( fn, c, kind, cplx, lay, opName ) {
	const get = cplx === 1 ? ( i, j ) => c.A[ i + ( j * c.lda ) ] : ( i, j ) => [ c.A[ 2 * ( i + ( j * c.lda ) ) ], c.A[ ( 2 * ( i + ( j * c.lda ) ) ) + 1 ] ];
	const P = placeMatrix( get, c.M, c.N, lay, cplx );
	const X = placeVec( c.x, c.lenx, c.incx, cplx );
	const Y = placeVec( c.y, c.leny, c.incy, cplx );
	let A = P.buf, x = X.buf, y = Y.buf, alpha = c.alpha, beta = c.beta;
	if ( cplx === 2 ) {
		A = new Complex128Array( P.buf.buffer ); x = new Complex128Array( X.buf.buffer ); y = new Complex128Array( Y.buf.buffer );
		alpha = new Complex128( c.alpha[ 0 ], c.alpha[ 1 ] ); beta = new Complex128( c.beta[ 0 ], c.beta[ 1 ] );
	}
	if ( kind === 'ge' ) fn( opName, c.M, c.N, alpha, A, P.s1, P.s2, P.off, x, c.incx, X.off, beta, y, c.incy, Y.off );
	else fn( opName, c.N, alpha, A, P.s1, P.s2, P.off, x, c.incx, X.off, beta, y, c.incy, Y.off );
	return Y.buf.subarray( cplx );
}

export function check( { dir, kind, cplx, ops, opNames, kernel, variants, seed = 1234 } ) {
	const cases = genCases( kind, ops, cplx, seed );
	writeCases( cases, kind, cplx, dir + '/cases.bin' );
	if ( !fs.existsSync( dir + '/drv' ) ) buildFortran( dir, 'driver.f90', kernel );
	const out = runFortran( dir, dir + '/cases.bin', dir + '/out.bin' );
	let pos = 0;
	const stats = {};
	const firstFail = {};
	for ( let ci = 0; ci < cases.length; ci++ ) {
		const c = cases[ ci ];
		const ny = vlen( c.leny, c.incy ) * cplx;
		const yF = out.subarray( pos, pos + ny );
		pos += ny;
		for ( const [ vname, fn ] of Object.entries( variants ) ) {
			for ( const lay of layouts( c.M, c.N ) ) {
				const key = vname + ' ' + opNames[ c.op ] + ' ' + lay.tag;
				stats[ key ] = stats[ key ] || [ 0, 0 ];
				stats[ key ][ 0 ]++;
				const yJ = runVariant( fn, c, kind, cplx, lay, opNames[ c.op ] );
				if ( !bitsEqual( new Float64Array( yJ ), new Float64Array( yF ) ) ) {
					stats[ key ][ 1 ]++;
					if ( !firstFail[ key ] ) firstFail[ key ] = `case ${ci} M=${c.M} N=${c.N} incx=${c.incx} incy=${c.incy} alpha=${c.alpha} beta=${c.beta}`;
				}
			}
		}
	}
	if ( pos !== out.length ) throw new Error( 'fortran output length mismatch ' + pos + ' ' + out.length );
	console.log( `cases: ${cases.length} (x ${layouts( 1, 1 ).length} layouts)` );
	for ( const [ k, [ n, f ] ] of Object.entries( stats ) ) console.log( k.padEnd( 34 ) + ` ${n - f}/${n} bit-identical` + ( f ? `  first fail: ${firstFail[ k ]}` : '' ) );
	return stats;
}
