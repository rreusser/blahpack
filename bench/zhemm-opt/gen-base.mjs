// Generates lib/blas/zhemm/lib/base.js: a 2x2 complex register-tiled zhemm in
// the reference's per-element order (ticket 0133, CONVENTIONS X8).
//
// usage: node bench/zhemm-opt/gen-base.mjs [--check] [out]   (default: lib/blas/zhemm/lib/base.js)
//
// The tile kernels (unrolled 2x2/2x1/1x2/1x1 complex register tiles with
// straight-line 2x2 diagonal blocks) are generated here; the rest of the file
// is base.template.js (marker @@GENERATED@@). Edit the template or this
// script, never base.js, then regenerate. With --check, exits 1 when base.js
// differs from what this script generates.
//
// Complex products are written as gfortran inlines them, x*y = (xr*yr - xi*yi,
// xr*yi + xi*yr) (bitwise commutative), and B*DCONJG(A) as
// (br*ar + bi*ai, bi*ar - br*ai), which is the same bits.
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const HERE = path.dirname( fileURLToPath( import.meta.url ) );
const ROOT = path.resolve( HERE, '../..' );
const CHECK = process.argv.includes( '--check' );
const OUT = process.argv.slice( 2 ).find( ( a ) => a !== '--check' ) || path.join( ROOT, 'lib/blas/zhemm/lib/base.js' );
const R2 = [ 0, 1 ];
const I = '\t\t';

const declare = ( vars ) => {
	const s = [];
	for ( let k = 0; k < vars.length; k += 16 ) s.push( `\tlet ${vars.slice( k, k + 16 ).join( ', ' )};` );
	return s.join( '\n' );
};
const acc = ( r, x ) => `c${r}${x}`;
const qv = ( r, x ) => `q${r}${x}`;

// c += x*y, with x and y given as name prefixes (xR/xI):
const mac = ( c, x, y ) => `${c}R += ( ${x}R * ${y}R ) - ( ${x}I * ${y}I ); ${c}I += ( ${x}R * ${y}I ) + ( ${x}I * ${y}R );`;
// c += x*conj(y):
const macConj = ( c, x, y ) => `${c}R += ( ${x}R * ${y}R ) + ( ${x}I * ${y}I ); ${c}I += ( ${x}I * ${y}R ) - ( ${x}R * ${y}I );`;
// t = alpha*x:
const scale = ( t, x ) => `${t}R = ( aR * ${x}R ) - ( aI * ${x}I ); ${t}I = ( aR * ${x}I ) + ( aI * ${x}R );`;
const ld = ( v, arr, idx ) => {
	const m = /^(.*) \+ (\d+)$/.exec( idx );
	const im = m ? `${m[ 1 ]} + ${+m[ 2 ] + 1}` : ( /^\d+$/.test( idx ) ? String( +idx + 1 ) : `${idx} + 1` );
	return `${v}R = ${arr}[ ${idx} ]; ${v}I = ${arr}[ ${im} ];`;
};

function cPointers( XX, RR ) {
	const L = [];
	L.push( `${I}${qv( 0, 0 )} = oc + ( i * sc1 ) + ( j * sc2 );` );
	if ( XX.length > 1 ) L.push( `${I}${qv( 0, 1 )} = ${qv( 0, 0 )} + sc2;` );
	if ( RR.length > 1 ) {
		L.push( `${I}${qv( 1, 0 )} = ${qv( 0, 0 )} + sc1;` );
		if ( XX.length > 1 ) L.push( `${I}${qv( 1, 1 )} = ${qv( 1, 0 )} + sc2;` );
	}
	return L.join( '\n' );
}
function loadTile( RR, XX ) {
	return RR.map( ( r ) => I + XX.map( ( x ) => `${acc( r, x )}R = C[ ${qv( r, x )} ]; ${acc( r, x )}I = C[ ${qv( r, x )} + 1 ];` ).join( ' ' ) ).join( '\n' );
}
function storeTile( RR, XX ) {
	return RR.map( ( r ) => I + XX.map( ( x ) => `C[ ${qv( r, x )} ] = ${acc( r, x )}R; C[ ${qv( r, x )} + 1 ] = ${acc( r, x )}I;` ).join( ' ' ) ).join( '\n' );
}
function zeroTile( RR, XX ) {
	return RR.map( ( r ) => I + XX.map( ( x ) => `${acc( r, x )}R = 0.0; ${acc( r, x )}I = 0.0;` ).join( ' ' ) ).join( '\n' );
}
const accVars = ( RR, XX ) => RR.flatMap( ( r ) => XX.flatMap( ( x ) => [ acc( r, x ) + 'R', acc( r, x ) + 'I' ] ) );
const cplx = ( names ) => names.flatMap( ( n ) => [ n + 'R', n + 'I' ] );

const LEFT_PARAMS = [
	'* @param {NonNegativeInteger} M - order of A',
	'* @param {number} aR - real part of alpha',
	'* @param {number} aI - imaginary part of alpha',
	'* @param {Float64Array} A - A, interleaved doubles (stored triangle only)',
	'* @param {integer} sa1 - stride of the first dimension of A (doubles)',
	'* @param {integer} sa2 - stride of the second dimension of A (doubles)',
	'* @param {NonNegativeInteger} oa - index offset for A (doubles)',
	'* @param {Float64Array} B - B, interleaved doubles',
	'* @param {integer} sb1 - stride of the first dimension of B (doubles)',
	'* @param {integer} sb2 - stride of the second dimension of B (doubles)',
	'* @param {NonNegativeInteger} ob - index offset for B (doubles)',
	'* @param {number} bR - real part of beta',
	'* @param {number} bI - imaginary part of beta',
	'* @param {Float64Array} C - C, interleaved doubles',
	'* @param {integer} sc1 - stride of the first dimension of C (doubles)',
	'* @param {integer} sc2 - stride of the second dimension of C (doubles)',
	'* @param {NonNegativeInteger} oc - index offset for C (doubles)',
	'* @param {NonNegativeInteger} i - first row of the tiles (even)',
	'* @param {NonNegativeInteger} j0 - first column (start of the column panel)',
	'* @param {NonNegativeInteger} j1 - end column (exclusive; `j1 - j0` even)'
];

// side = 'left', rows i, i+1, column pairs j0..j1-1. full: the whole element, with
// alpha*B read from PB (packed from row 0); otherwise the head: the dot part,
// the combine and the 2x2 diagonal block, with alpha*B formed in the tile.
function leftGen( upper, full ) {
	const XX = R2;
	const RR = R2;
	const name = ( full ? 'leftFull' : 'leftHead' ) + ( upper ? 'Upper' : 'Lower' );
	const L = [];
	L.push( '/**' );
	if ( full ) {
		L.push( `* Computes rows \`i, i+1\` of C for the column pairs \`j0..j1-1\` (side = 'left', ${upper ? 'upper' : 'lower'} triangle), each element whole, with \`alpha*B\` read from \`PB\`.` );
	} else {
		L.push( `* Computes rows \`i, i+1\` of C for the column pairs \`j0..j1-1\` (side = 'left', ${upper ? 'upper' : 'lower'} triangle) up to the end of the diagonal block: the dot part, the combine with \`beta*C\`, and the axpy term inside the 2x2 diagonal block.` );
	}
	L.push( '*' );
	L.push( '* ## Notes' );
	L.push( '*' );
	if ( upper ) {
		L.push( '* -   Element `(i+r, j+x)`: `t = sum B(k,j+x)*conj(A(k,i+r))` for `k = 0..i+r-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*DBLE(A(i+r,i+r))) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r+1..M-1` ascending.' + ( full ? '' : ' Only `l <= i+1` here; the rest (`l >= i+2`) is `leftTailUpper`.' ) );
	} else {
		L.push( '* -   Element `(i+r, j+x)`: `t = sum B(k,j+x)*conj(A(k,i+r))` for `k = i+r+1..M-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*DBLE(A(i+r,i+r))) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r-1` down to `0`.' + ( full ? '' : ' Only `l >= i` here; the rest (`l < i`, descending) is `leftTailLower`.' ) );
	}
	if ( full ) L.push( '* -   `PB` holds `alpha*B(l,j+x)` for the column panel from row 0: column pair `j` at `(j-j0)*2*KC`, row `l` at `4*l`.' );
	L.push( '*' );
	L.push( '* @private' );
	L.push( ...LEFT_PARAMS );
	L.push( '*/' );
	L.push( `function ${name}( M, aR, aI, A, sa1, sa2, oa, B, sb1, sb2, ob, bR, bI, C, sc1, sc2, oc, i, j0, j1 ) {` );
	L.push( '\t// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).' );
	const vars = [ ...accVars( RR, XX ), ...cplx( [ 'a0', 'a1', 'b0', 'b1', 't00', 't01', 't10', 't11', 'v', 'u', 'x' ] ), 'pb0', 'pb1', 'q00', 'q01', 'q10', 'q11', 'j', 'k', 'pak', 'pbk' ];
	if ( full ) vars.push( 'pp', 'pal' );
	L.push( declare( vars ) );
	L.push( '' );
	L.push( '\tconst bz = ( bR === 0.0 && bI === 0.0 );' );
	L.push( '' );
	L.push( '\t// Columns i, i+1 and rows i, i+1 of A; its diagonal (real part only); the off-diagonal entry of the 2x2 diagonal block:' );
	L.push( '\tconst pa0 = oa + ( i * sa2 );' );
	L.push( '\tconst pa1 = pa0 + sa2;' );
	if ( full ) {
		L.push( '\tconst pr0 = oa + ( i * sa1 );' );
		L.push( '\tconst pr1 = pr0 + sa1;' );
	}
	L.push( '\tconst d0 = A[ pa0 + ( i * sa1 ) ];' );
	L.push( '\tconst d1 = A[ pa1 + ( ( i + 1 ) * sa1 ) ];' );
	L.push( upper ? '\tconst pe = pa1 + ( i * sa1 ); // A(i,i+1)' : '\tconst pe = pa0 + ( ( i + 1 ) * sa1 ); // A(i+1,i)' );
	L.push( '\tconst eR = A[ pe ];' );
	L.push( '\tconst eI = A[ pe + 1 ];' );
	L.push( '\tconst ib0 = i * sb1;' );
	if ( !( upper && full ) ) L.push( '\tconst ib1 = ib0 + sb1;' );
	L.push( '' );
	L.push( '\tfor ( j = j0; j < j1; j += 2 ) {' );
	L.push( `${I}pb0 = ob + ( j * sb2 );` );
	L.push( `${I}pb1 = pb0 + sb2;` );
	L.push( cPointers( XX, RR ) );
	L.push( zeroTile( RR, XX ) );
	const dotLoop = ( lo, hi ) => [
		`${I}for ( k = ${lo}, pak = k * sa1, pbk = k * sb1; k < ${hi}; k++, pak += sa1, pbk += sb1 ) {`,
		`${I}\t${ld( 'a0', 'A', 'pa0 + pak' )} ${ld( 'a1', 'A', 'pa1 + pak' )}`,
		`${I}\t${ld( 'b0', 'B', 'pb0 + pbk' )} ${ld( 'b1', 'B', 'pb1 + pbk' )}`,
		...RR.map( ( r ) => `${I}\t` + XX.map( ( x ) => macConj( acc( r, x ), `b${x}`, `a${r}` ) ).join( ' ' ) ),
		`${I}}`
	].join( '\n' );
	// The block's dot term: row rr, B row ib:
	const blockDot = ( rr, ib ) => [
		`${I}${ld( 'b0', 'B', `pb0 + ${ib}` )} ${ld( 'b1', 'B', `pb1 + ${ib}` )}`,
		`${I}` + XX.map( ( x ) => macConj( acc( rr, x ), `b${x}`, 'e' ) ).join( ' ' )
	].join( '\n' );
	if ( upper ) {
		L.push( `${I}// Dot part, k < i:` );
		L.push( dotLoop( '0', 'i' ) );
		L.push( `${I}// Diagonal block: row i+1's dot term (k = i):` );
		L.push( blockDot( 1, 'ib0' ) );
	} else {
		L.push( `${I}// Diagonal block: row i's dot term (k = i+1):` );
		L.push( blockDot( 0, 'ib1' ) );
		L.push( `${I}// Dot part, k >= i+2:` );
		L.push( dotLoop( 'i + 2', 'M' ) );
	}
	// TEMP1 = ALPHA*B(i+r, j+x):
	L.push( `${I}// TEMP1 = ALPHA*B(i+r,j+x):` );
	if ( full ) {
		L.push( `${I}pp = ( ( j - j0 ) * 2 * KC ) + ( i * 4 );` );
		L.push( `${I}${ld( 't00', 'PB', 'pp' )} ${ld( 't01', 'PB', 'pp + 2' )}` );
		L.push( `${I}${ld( 't10', 'PB', 'pp + 4' )} ${ld( 't11', 'PB', 'pp + 6' )}` );
	} else {
		for ( const r of RR ) {
			for ( const x of XX ) {
				L.push( `${I}${ld( 'x', 'B', `pb${x} + ib${r}` )} ${scale( `t${r}${x}`, 'x' )}` );
			}
		}
	}
	L.push( `${I}// Combine: BETA*C + TEMP1*DBLE(A(I,I)) + ALPHA*TEMP2 (no BETA*C when BETA = 0):` );
	const comb = ( withC ) => {
		const s = [];
		for ( const r of RR ) {
			for ( const x of XX ) {
				const c = acc( r, x );
				const t = `t${r}${x}`;
				s.push( `${I}\tvR = mixed.rmulRe( d${r}, ${t}R, ${t}I ); vI = mixed.rmulIm( d${r}, ${t}R, ${t}I ); uR = ( aR * ${c}R ) - ( aI * ${c}I ); uI = ( aR * ${c}I ) + ( aI * ${c}R );` );
				if ( withC ) {
					s.push( `${I}\t${ld( 'x', 'C', qv( r, x ) )} ${c}R = ( ( ( bR * xR ) - ( bI * xI ) ) + vR ) + uR; ${c}I = ( ( ( bR * xI ) + ( bI * xR ) ) + vI ) + uI;` );
				} else {
					s.push( `${I}\t${c}R = vR + uR; ${c}I = vI + uI;` );
				}
			}
		}
		return s.join( '\n' );
	};
	L.push( `${I}if ( bz ) {` );
	L.push( comb( false ) );
	L.push( `${I}} else {` );
	L.push( comb( true ) );
	L.push( `${I}}` );
	if ( upper ) {
		L.push( `${I}// Diagonal block: row i's axpy term (l = i+1):` );
		L.push( `${I}` + XX.map( ( x ) => mac( acc( 0, x ), `t1${x}`, 'e' ) ).join( ' ' ) );
	} else {
		L.push( `${I}// Diagonal block: row i+1's axpy term (l = i):` );
		L.push( `${I}` + XX.map( ( x ) => mac( acc( 1, x ), `t0${x}`, 'e' ) ).join( ' ' ) );
	}
	if ( full ) {
		L.push( `${I}// Axpy part, ${upper ? 'l >= i+2 ascending' : 'l < i descending'}, along rows i, i+1 of A:` );
		if ( upper ) {
			L.push( `${I}for ( k = i + 2, pal = k * sa2, pp = ( ( j - j0 ) * 2 * KC ) + ( k * 4 ); k < M; k++, pal += sa2, pp += 4 ) {` );
		} else {
			L.push( `${I}for ( k = i - 1, pal = k * sa2, pp = ( ( j - j0 ) * 2 * KC ) + ( k * 4 ); k >= 0; k--, pal -= sa2, pp -= 4 ) {` );
		}
		L.push( `${I}\t${ld( 'a0', 'A', 'pr0 + pal' )} ${ld( 'a1', 'A', 'pr1 + pal' )}` );
		L.push( `${I}\t${ld( 'b0', 'PB', 'pp' )} ${ld( 'b1', 'PB', 'pp + 2' )}` );
		for ( const r of RR ) L.push( `${I}\t` + XX.map( ( x ) => mac( acc( r, x ), `b${x}`, `a${r}` ) ).join( ' ' ) );
		L.push( `${I}}` );
	}
	L.push( storeTile( RR, XX ) );
	L.push( '\t}' );
	L.push( '}' );
	return L.join( '\n' );
}

function tailGen( upper ) {
	const XX = R2;
	const RR = R2;
	const name = upper ? 'leftTailUpper' : 'leftTailLower';
	const L = [];
	L.push( '/**' );
	L.push( `* Accumulates the axpy terms \`c += (alpha*B(l,j+x))*A(i+r,l)\` for \`l = ${upper ? 'lo..hi-1` ascending' : 'hi-1` down to `lo`'} into rows \`i, i+1\` of C, column pairs \`j0..j1-1\` (side = 'left', ${upper ? 'upper' : 'lower'} triangle).` );
	L.push( '*' );
	L.push( '* ## Notes' );
	L.push( '*' );
	L.push( '* -   `PA` holds `A(i+r,l)` interleaved by `l` from `lo`; `PB` holds `alpha*B(l,j+x)` for the K-panel from `kc`, column pair `j` at `(j-j0)*2*KC`. C is stored between panels and reloaded, which is exact.' );
	L.push( '*' );
	L.push( '* @private' );
	L.push( '* @param {Float64Array} C - C, interleaved doubles' );
	L.push( '* @param {integer} sc1 - stride of the first dimension of C (doubles)' );
	L.push( '* @param {integer} sc2 - stride of the second dimension of C (doubles)' );
	L.push( '* @param {NonNegativeInteger} oc - index offset for C (doubles)' );
	L.push( '* @param {NonNegativeInteger} i - first row of the tiles (even)' );
	L.push( '* @param {NonNegativeInteger} j0 - first column (start of the column panel held in `PB`)' );
	L.push( '* @param {NonNegativeInteger} j1 - end column (exclusive; `j1 - j0` even)' );
	L.push( '* @param {NonNegativeInteger} kc - first row of the K-panel held in `PB`' );
	L.push( '* @param {NonNegativeInteger} lo - first l' );
	L.push( '* @param {NonNegativeInteger} hi - end l (exclusive)' );
	L.push( '*/' );
	L.push( `function ${name}( C, sc1, sc2, oc, i, j0, j1, kc, lo, hi ) {` );
	L.push( '\t// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).' );
	L.push( declare( [ ...accVars( RR, XX ), ...cplx( [ 'a0', 'a1', 'b0', 'b1' ] ), 'q00', 'q01', 'q10', 'q11', 'j', 'l', 'pa', 'pp' ] ) );
	L.push( '' );
	L.push( '\tfor ( j = j0; j < j1; j += 2 ) {' );
	L.push( cPointers( XX, RR ) );
	L.push( loadTile( RR, XX ) );
	if ( upper ) {
		L.push( `${I}for ( l = lo, pa = 0, pp = ( ( j - j0 ) * 2 * KC ) + ( ( lo - kc ) * 4 ); l < hi; l++, pa += 4, pp += 4 ) {` );
	} else {
		L.push( `${I}for ( l = hi - 1, pa = ( hi - 1 - lo ) * 4, pp = ( ( j - j0 ) * 2 * KC ) + ( ( hi - 1 - kc ) * 4 ); l >= lo; l--, pa -= 4, pp -= 4 ) {` );
	}
	L.push( `${I}\t${ld( 'a0', 'PA', 'pa' )} ${ld( 'a1', 'PA', 'pa + 2' )}` );
	L.push( `${I}\t${ld( 'b0', 'PB', 'pp' )} ${ld( 'b1', 'PB', 'pp + 2' )}` );
	for ( const r of RR ) L.push( `${I}\t` + XX.map( ( x ) => mac( acc( r, x ), `b${x}`, `a${r}` ) ).join( ' ' ) );
	L.push( `${I}}` );
	L.push( storeTile( RR, XX ) );
	L.push( '\t}' );
	L.push( '}' );
	return L.join( '\n' );
}

// side = 'right' tile of nr rows x nc columns (nr, nc in {1, 2}).
function rightGen( nr, nc, name ) {
	const RR = [ ...Array( nr ).keys() ];
	const XX = [ ...Array( nc ).keys() ];
	const L = [];
	const loop = ( lo, hi ) => [
		`${I}for ( k = ${lo}, pk = ( ${lo} - kc ) * ${2 * nc}, pbk = ${lo} * sb2; k < ${hi}; k++, pk += ${2 * nc}, pbk += sb2 ) {`,
		`${I}\t` + RR.map( ( r ) => ld( `b${r}`, 'B', `rb${r} + pbk` ) ).join( ' ' ),
		`${I}\t` + XX.map( ( x ) => ld( `p${x}`, 'PB', x ? `pk + ${2 * x}` : 'pk' ) ).join( ' ' ),
		...RR.map( ( r ) => `${I}\t` + XX.map( ( x ) => mac( acc( r, x ), `p${x}`, `b${r}` ) ).join( ' ' ) ),
		`${I}}`
	].join( '\n' );
	const what = ( nr === 2 ) ? ( nc === 2 ? 'the 2x2 tiles of C in rows `i0..i1-1` and columns `j, j+1`' : 'the 2x1 tiles of C in rows `i0..i1-1` and column `j`' ) : ( nc === 2 ? 'rows `i0..i1-1` of C, one at a time, in columns `j, j+1`' : 'rows `i0..i1-1` of C, one at a time, in column `j`' );
	L.push( '/**' );
	L.push( `* Accumulates the K-panel \`[kc, kcEnd)\` into ${what} (side = 'right'), in the reference's order.` );
	L.push( '*' );
	L.push( '* ## Notes' );
	L.push( '*' );
	if ( nr === 2 && nc === 2 ) {
		L.push( '* -   Element `(i, j+x)`: `c = beta*C + (alpha*DBLE(A(j+x,j+x)))*B(i,j+x)` (on the first panel; no `beta*C` when `beta = 0`), then `c += (alpha*H(k,j+x))*B(i,k)` for `k` ascending, skipping `k = j+x`. `PB` holds `alpha*H(k,j+x)` for the panel, interleaved by `k`, and `PD` the `alpha*DBLE(A(j+x,j+x))`. The 2x2 diagonal block, where each column skips a different `k`, is straight-line code. C is stored between panels and reloaded, which is exact.' );
	} else {
		L.push( '* -   The same order as `rightTiles`, for the rows or columns left over from the 2x2 tiles.' );
	}
	L.push( '*' );
	L.push( '* @private' );
	L.push( '* @param {Float64Array} B - B, interleaved doubles' );
	L.push( '* @param {integer} sb1 - stride of the first dimension of B (doubles)' );
	L.push( '* @param {integer} sb2 - stride of the second dimension of B (doubles)' );
	L.push( '* @param {NonNegativeInteger} ob - index offset for B (doubles)' );
	L.push( '* @param {number} bR - real part of beta' );
	L.push( '* @param {number} bI - imaginary part of beta' );
	L.push( '* @param {Float64Array} C - C, interleaved doubles' );
	L.push( '* @param {integer} sc1 - stride of the first dimension of C (doubles)' );
	L.push( '* @param {integer} sc2 - stride of the second dimension of C (doubles)' );
	L.push( '* @param {NonNegativeInteger} oc - index offset for C (doubles)' );
	L.push( `* @param {NonNegativeInteger} j - ${nc === 2 ? 'first column of the tile (even)' : 'column'}` );
	L.push( '* @param {NonNegativeInteger} kc - panel start (multiple of `KC`)' );
	L.push( '* @param {NonNegativeInteger} kcEnd - panel end (exclusive)' );
	L.push( `* @param {NonNegativeInteger} i0 - first row${nr === 2 ? ' (even)' : ''}` );
	L.push( `* @param {NonNegativeInteger} i1 - end row (exclusive${nr === 2 ? '; `i1 - i0` even' : ''})` );
	L.push( '*/' );
	L.push( `function ${name}( B, sb1, sb2, ob, bR, bI, C, sc1, sc2, oc, j, kc, kcEnd, i0, i1 ) {` );
	if ( nr === 2 ) L.push( '\t// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).' );
	const qs = RR.flatMap( ( r ) => XX.map( ( x ) => qv( r, x ) ) );
	L.push( declare( [ ...accVars( RR, XX ), ...cplx( XX.map( ( x ) => `p${x}` ) ), ...cplx( RR.map( ( r ) => `b${r}` ) ), 'vR', 'vI', 'xR', 'xI', ...RR.map( ( r ) => `rb${r}` ), ...qs, 'i', 'k', 'pbk', 'pk' ] ) );
	L.push( '' );
	L.push( '\tconst bz = ( bR === 0.0 && bI === 0.0 );' );
	L.push( '\tconst first = ( kc === 0 );' );
	if ( nc === 2 ) L.push( '\tconst blk = ( j >= kc && j < kcEnd ); // the diagonal block lies in this panel' );
	L.push( '\tconst hi1 = ( j < kcEnd ) ? j : kcEnd;' );
	L.push( `\tconst lo2 = ( j + ${nc} > kc ) ? j + ${nc} : kc;` );
	L.push( '' );
	L.push( `\tfor ( i = i0; i < i1; ${nr === 2 ? 'i += 2' : 'i++'} ) {` );
	L.push( `${I}rb0 = ob + ( i * sb1 );` );
	if ( nr === 2 ) L.push( `${I}rb1 = rb0 + sb1;` );
	L.push( cPointers( XX, RR ) );
	// init: c = BETA*C + TEMP1*B(I,J) with TEMP1 = ALPHA*DBLE(A(J,J)) (no BETA*C when BETA = 0)
	L.push( `${I}if ( first ) {` );
	for ( const x of XX ) {
		L.push( `${I}\tpbk = ( j + ${x} ) * sb2; ${ld( `p${x}`, 'PD', String( 2 * x ) )}` );
		for ( const r of RR ) {
			const c = acc( r, x );
			L.push( `${I}\t${ld( `b${r}`, 'B', `rb${r} + pbk` )} vR = ( p${x}R * b${r}R ) - ( p${x}I * b${r}I ); vI = ( p${x}R * b${r}I ) + ( p${x}I * b${r}R );` );
			L.push( `${I}\tif ( bz ) {` );
			L.push( `${I}\t\t${c}R = vR; ${c}I = vI;` );
			L.push( `${I}\t} else {` );
			L.push( `${I}\t\t${ld( 'x', 'C', qv( r, x ) )} ${c}R = ( ( bR * xR ) - ( bI * xI ) ) + vR; ${c}I = ( ( bR * xI ) + ( bI * xR ) ) + vI;` );
			L.push( `${I}\t}` );
		}
	}
	L.push( `${I}} else {` );
	L.push( loadTile( RR, XX ).replace( /^/gm, '\t' ) );
	L.push( `${I}}` );
	L.push( loop( 'kc', 'hi1' ) );
	if ( nc === 2 ) {
		// k = j: column j+1 takes the term; k = j+1: column j.
		L.push( `${I}if ( blk ) {` );
		L.push( `${I}\t// pbk = j*sb2 and pk = (j-kc)*4 from the loop above (it stops at k = j, or starts there when kc = j)` );
		L.push( `${I}\t` + RR.map( ( r ) => ld( `b${r}`, 'B', `rb${r} + pbk` ) ).join( ' ' ) + ' ' + ld( 'p1', 'PB', 'pk + 2' ) );
		L.push( `${I}\t` + RR.map( ( r ) => mac( acc( r, 1 ), 'p1', `b${r}` ) ).join( ' ' ) );
		L.push( `${I}\tpbk += sb2; pk += 4;` );
		L.push( `${I}\t` + RR.map( ( r ) => ld( `b${r}`, 'B', `rb${r} + pbk` ) ).join( ' ' ) + ' ' + ld( 'p0', 'PB', 'pk' ) );
		L.push( `${I}\t` + RR.map( ( r ) => mac( acc( r, 0 ), 'p0', `b${r}` ) ).join( ' ' ) );
		L.push( `${I}}` );
	}
	L.push( loop( 'lo2', 'kcEnd' ) );
	L.push( storeTile( RR, XX ) );
	L.push( '\t}' );
	L.push( '}' );
	return L.join( '\n' );
}

const template = fs.readFileSync( path.join( HERE, 'base.template.js' ), 'utf8' );
const generated = [
	leftGen( true, true ), leftGen( false, true ), leftGen( true, false ), leftGen( false, false ),
	tailGen( true ), tailGen( false ),
	rightGen( 2, 2, 'rightTiles' ), rightGen( 1, 2, 'rightRow' ), rightGen( 2, 1, 'rightCol' ), rightGen( 1, 1, 'rightElem' )
].join( '\n\n' );
const src = template.replace( '// @@GENERATED@@\n', '// The tile functions below are generated by bench/zhemm-opt/gen-base.mjs.\n\n' + generated + '\n' );
if ( CHECK ) {
	if ( fs.readFileSync( OUT, 'utf8' ) !== src ) {
		console.error( 'zhemm: ' + path.relative( ROOT, OUT ) + ' differs from what bench/zhemm-opt/gen-base.mjs generates; regenerate it with `node bench/zhemm-opt/gen-base.mjs`.' );
		process.exit( 1 );
	}
	console.log( 'zhemm: base.js in sync with its generator' );
} else {
	fs.writeFileSync( OUT, src );
	console.log( 'wrote ' + OUT );
}
