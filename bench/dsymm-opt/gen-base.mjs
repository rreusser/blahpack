// Generates lib/blas/dsymm/lib/base.js: a 4x4 register-tiled dsymm in the
// reference's per-element order (ticket 0133, CONVENTIONS X8).
//
// usage: node bench/dsymm-opt/gen-base.mjs [out]   (default: lib/blas/dsymm/lib/base.js)
//
// The tile kernels (straight-line diagonal blocks, unrolled 4x4/4x1/1x4
// register tiles) are generated here; the rest of the file is
// base.template.js (marker @@GENERATED@@). Edit the template or this script,
// never base.js, then run this and check bench/audit-0133/dsymm/conv/check.mjs.
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = path.resolve( path.dirname( fileURLToPath( import.meta.url ) ), '../..' );
const CHECK = process.argv.includes( '--check' );
const OUT = process.argv.slice( 2 ).find( ( a ) => a !== '--check' ) || path.join( ROOT, 'lib/blas/dsymm/lib/base.js' );
const R4 = [ 0, 1, 2, 3 ];
let XC = R4; // columns of the left-side tile being generated (4, or 1 for leftover columns)
const xvars = ( pre ) => XC.map( ( x ) => pre + x );
const declare = ( vars ) => { const s = []; for ( let k = 0; k < vars.length; k += 16 ) s.push( `\tlet ${vars.slice( k, k + 16 ).join( ', ' )};` ); return s.join( '\n' ); };

const acc = ( r, x ) => `c${r}${x}`;
const accList = () => R4.flatMap( ( r ) => R4.map( ( x ) => acc( r, x ) ) );

// C(i+r, j+x) in a tile whose column pointers are q0..q3 and row offsets rs0..rs3:
const cel = ( r, x ) => ( r === 0 ) ? `C[ q${x} ]` : `C[ q${x} + rs${r} ]`;

function zeroTile( ind ) {
	return R4.map( ( r ) => ind + XC.map( ( x ) => `${acc( r, x )} = 0.0;` ).join( ' ' ) ).join( '\n' );
}
function loadTile( ind ) {
	return R4.map( ( r ) => ind + XC.map( ( x ) => `${acc( r, x )} = ${cel( r, x )};` ).join( ' ' ) ).join( '\n' );
}
function storeTile( ind ) {
	return R4.map( ( r ) => ind + XC.map( ( x ) => `${cel( r, x )} = ${acc( r, x )};` ).join( ' ' ) ).join( '\n' );
}
// c{r}{x} += u{x} * v{r} for all r, x:
function mac16( ind, u, v ) {
	return R4.map( ( r ) => ind + XC.map( ( x ) => `${acc( r, x )} += ${u}${x} * ${v}${r};` ).join( ' ' ) ).join( '\n' );
}

// Element A(i+m, i+n) of the stored triangle: column pointer pa{n} plus row offset ka{m}.
const aBlk = ( m, n ) => `A[ pa${n} + ka${m} ]`;

// The diagonal 4x4 block of the reduction index for side = 'left', in the
// reference order of each element. Rows r of the tile: dot terms for l' on
// one side of r (raw B), the combine at l' = r, axpy terms (alpha*B) on the
// other side. Upper: one pass over l' ascending. Lower: dot terms ascending
// (emitted before the long dot loop), then combine and axpy terms descending.
function scaleB( ind ) {
	return ind + XC.map( ( x ) => `b${x} *= alpha;` ).join( ' ' );
}
function dotTerms( ind, lp, rows ) {
	// c{r}{x} += B(i+l', j+x) * A(i+l', i+r) (stored triangle: A(min, max) upper or A(max, min) lower)
	const s = [];
	for ( const r of rows ) {
		s.push( `${ind}a${r} = ${aBlk( lp, r )};` + XC.map( ( x ) => ` ${acc( r, x )} += b${x} * a${r};` ).join( '' ) );
	}
	return s.join( '\n' );
}
function axpyTerms( ind, lp, rows ) {
	// c{r}{x} += (alpha*B(i+l', j+x)) * A(i+r, i+l')
	const s = [];
	for ( const r of rows ) {
		s.push( `${ind}a${r} = ${aBlk( r, lp )};` + XC.map( ( x ) => ` ${acc( r, x )} += b${x} * a${r};` ).join( '' ) );
	}
	return s.join( '\n' );
}
function combine( ind, r ) {
	// c = BETA*C + (ALPHA*B(I,J))*A(I,I) + ALPHA*TEMP2 (no BETA*C when BETA = 0)
	const s = [];
	s.push( `${ind}d = ${aBlk( r, r )};` );
	s.push( `${ind}if ( bz ) {` );
	for ( const x of XC ) s.push( `${ind}\t${acc( r, x )} = ( b${x} * d ) + ( alpha * ${acc( r, x )} );` );
	s.push( `${ind}} else {` );
	for ( const x of XC ) s.push( `${ind}\t${acc( r, x )} = ( ( beta * ${cel( r, x )} ) + ( b${x} * d ) ) + ( alpha * ${acc( r, x )} );` );
	s.push( `${ind}}` );
	return s.join( '\n' );
}

function headFn( upper, nc, full ) {
	XC = ( nc === 1 ) ? [ 0 ] : R4;
	const name = ( full ? 'leftFull' : 'leftHead' ) + ( upper ? 'Upper' : 'Lower' ) + ( nc === 1 ? 'Col' : '' );
	const I = '\t\t';
	const L = [];
	const dotLoop = ( lo, hi ) => [
		`${I}for ( l = ${lo}, pak = l * sar, pbk = l * sbr; l < ${hi}; l++, pak += sar, pbk += sbr ) {`,
		`${I}\t` + R4.map( ( r ) => `a${r} = A[ pa${r} + pak ];` ).join( ' ' ),
		`${I}\t` + XC.map( ( x ) => `b${x} = B[ pb${x} + pbk ];` ).join( ' ' ),
		mac16( I + '\t', 'b', 'a' ),
		`${I}}`
	].join( '\n' );
	L.push( '/**' );
	const cols = ( nc === 4 ) ? 'the column tiles `j0..j1-1` (4x4 tiles)' : 'column `j0` (a 4x1 tile)';
	if ( full ) {
		L.push( `* Computes rows \`i..i+3\` of C for ${cols} (side = 'left', ${upper ? 'upper' : 'lower'} triangle), each element whole: the dot part (raw \`B\`), the combine with \`beta*C\`, and the axpy part, with \`alpha*B\` formed in the tile.` );
	} else {
		L.push( `* Computes rows \`i..i+3\` of C for ${cols} (side = 'left', ${upper ? 'upper' : 'lower'} triangle) up to the end of the diagonal block: the dot part of each element (raw \`B\`), the combine with \`beta*C\`, and the axpy terms inside the 4x4 diagonal block.` );
	}
	L.push( '*' );
	L.push( '* ## Notes' );
	L.push( '*' );
	if ( upper ) {
		L.push( '* -   Element `(i+r, j+x)`: `t = sum B(l,j+x)*A(l,i+r)` for `l = 0..i+r-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*A(i+r,i+r)) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r+1..` ascending.' + ( full ? '' : ' Only `l <= i+3` here; the rest of the axpy part (`l >= i+4`) is `leftTailUpper`.' ) );
	} else {
		L.push( '* -   Element `(i+r, j+x)`: `t = sum B(l,j+x)*A(l,i+r)` for `l = i+r+1..M-1` ascending, from zero; `c = (beta*C + (alpha*B(i+r,j+x))*A(i+r,i+r)) + alpha*t`; then `c += (alpha*B(l,j+x))*A(i+r,l)` for `l = i+r-1` down to `0`.' + ( full ? '' : ' Only `l >= i` here; the rest of the axpy part (`l < i`, descending) is `leftTailLower`.' ) );
	}
	L.push( '*' );
	L.push( '* @private' );
	L.push( '* @param {NonNegativeInteger} M - order of A' );
	L.push( '* @param {number} alpha - scalar multiplier for A*B' );
	L.push( '* @param {Float64Array} A - symmetric matrix (stored triangle only)' );
	L.push( '* @param {integer} sar - stride between rows of A' );
	L.push( '* @param {integer} sac - stride between columns of A' );
	L.push( '* @param {NonNegativeInteger} oa - index offset for A' );
	L.push( '* @param {Float64Array} B - input matrix' );
	L.push( '* @param {integer} sbr - stride between rows of B' );
	L.push( '* @param {integer} sbc - stride between columns of B' );
	L.push( '* @param {NonNegativeInteger} ob - index offset for B' );
	L.push( '* @param {number} beta - scalar multiplier for C' );
	L.push( '* @param {Float64Array} C - input/output matrix' );
	L.push( '* @param {integer} scr - stride between rows of C' );
	L.push( '* @param {integer} scc - stride between columns of C' );
	L.push( '* @param {NonNegativeInteger} oc - index offset for C' );
	L.push( '* @param {NonNegativeInteger} i - first row of the tile (multiple of 4)' );
	L.push( `* @param {NonNegativeInteger} j0 - ${nc === 4 ? 'first column (multiple of 4)' : 'column'}` );
	L.push( `* @param {NonNegativeInteger} j1 - end column (exclusive${nc === 4 ? '; `j1 - j0` a multiple of 4' : ''})` );
	L.push( '*/' );
	L.push( `function ${name}( M, alpha, A, sar, sac, oa, B, sbr, sbc, ob, beta, C, scr, scc, oc, i, j0, j1 ) {` );
	L.push( '\t// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).' );
	L.push( declare( [ ...R4.flatMap( ( r ) => XC.map( ( x ) => acc( r, x ) ) ), 'a0', 'a1', 'a2', 'a3', ...xvars( 'b' ), ...xvars( 'pb' ), ...xvars( 'q' ), 'j', 'l', 'pak', 'pbk', 'd' ] ) );
	L.push( '' );
	L.push( '\tconst bz = ( beta === 0.0 );' );
	L.push( '\tconst rs1 = scr;' );
	L.push( '\tconst rs2 = 2 * scr;' );
	L.push( '\tconst rs3 = 3 * scr;' );
	L.push( '' );
	L.push( '\t// Columns i..i+3 of A (pa) and the row offsets of rows i..i+3 (ka, in units of the row stride):' );
	L.push( '\tconst pa0 = oa + ( i * sac );' );
	L.push( '\tconst pa1 = pa0 + sac;' );
	L.push( '\tconst pa2 = pa1 + sac;' );
	L.push( '\tconst pa3 = pa2 + sac;' );
	L.push( '\tconst ka0 = i * sar;' );
	L.push( '\tconst ka1 = ka0 + sar;' );
	L.push( '\tconst ka2 = ka1 + sar;' );
	L.push( '\tconst ka3 = ka2 + sar;' );
	if ( full ) {
		L.push( '' );
		L.push( '\t// Rows i..i+3 of A:' );
		for ( const r of R4 ) L.push( `\tconst pr${r} = oa + ka${r};` );
	}
	L.push( '' );
	L.push( `\tfor ( j = j0; j < j1; j += ${nc} ) {` );
	L.push( `${I}pb0 = ob + ( j * sbc );` );
	for ( const x of XC.slice( 1 ) ) L.push( `${I}pb${x} = pb${x - 1} + sbc;` );
	L.push( `${I}q0 = oc + ( i * scr ) + ( j * scc );` );
	for ( const x of XC.slice( 1 ) ) L.push( `${I}q${x} = q${x - 1} + scc;` );
	L.push( zeroTile( I ) );
	// Row offsets for B in units of sbr are ka/sar: B(i+l', .) is at pb + (i+l')*sbr. Use a separate expression.
	const loadBrow = ( lp ) => `${I}pbk = ( i + ${lp} ) * sbr;\n${I}` + XC.map( ( x ) => `b${x} = B[ pb${x} + pbk ];` ).join( ' ' );
	if ( upper ) {
		L.push( `${I}// Dot part, l < i:` );
		L.push( dotLoop( '0', 'i' ) );
		L.push( `${I}// Diagonal block, l' = 0..3: dot terms (rows below l'), combine (row l'), axpy terms (rows above l'):` );
		for ( const lp of R4 ) {
			L.push( loadBrow( lp ) );
			const below = R4.filter( ( r ) => r > lp );
			if ( below.length ) L.push( dotTerms( I, lp, below ) );
			L.push( scaleB( I ) );
			L.push( combine( I, lp ) );
			const above = R4.filter( ( r ) => r < lp );
			if ( above.length ) L.push( axpyTerms( I, lp, above ) );
		}
	} else {
		L.push( `${I}// Diagonal block, dot terms (rows above l'), l' = 1..3 ascending:` );
		for ( const lp of [ 1, 2, 3 ] ) {
			L.push( loadBrow( lp ) );
			L.push( dotTerms( I, lp, R4.filter( ( r ) => r < lp ) ) );
		}
		L.push( `${I}// Dot part, l >= i+4:` );
		L.push( dotLoop( 'i + 4', 'M' ) );
		L.push( `${I}// Diagonal block, l' = 3..0: combine (row l'), axpy terms (rows below l'):` );
		for ( const lp of [ 3, 2, 1, 0 ] ) {
			L.push( loadBrow( lp ) );
			L.push( scaleB( I ) );
			L.push( combine( I, lp ) );
			const below = R4.filter( ( r ) => r > lp );
			if ( below.length ) L.push( axpyTerms( I, lp, below ) );
		}
	}
	if ( full ) {
		L.push( `${I}// Axpy part, ${upper ? 'l >= i+4 ascending' : 'l < i descending'}, along rows i..i+3 of A:` );
		L.push( upper ? `${I}for ( l = i + 4, pak = l * sac, pbk = l * sbr; l < M; l++, pak += sac, pbk += sbr ) {` : `${I}for ( l = i - 1, pak = l * sac, pbk = l * sbr; l >= 0; l--, pak -= sac, pbk -= sbr ) {` );
		L.push( `${I}\t` + R4.map( ( r ) => `a${r} = A[ pr${r} + pak ];` ).join( ' ' ) );
		L.push( `${I}\t` + XC.map( ( x ) => `b${x} = alpha * B[ pb${x} + pbk ];` ).join( ' ' ) );
		L.push( mac16( I + '\t', 'b', 'a' ) );
		L.push( `${I}}` );
	}
	L.push( storeTile( I ) );
	L.push( '\t}' );
	L.push( '}' );
	return L.join( '\n' );
}

// side = 'right' tile of nr rows x nc columns (nr, nc in {1, 4}).
function rightGen( nr, nc, name ) {
	const RR = [ ...Array( nr ).keys() ];
	const XX = [ ...Array( nc ).keys() ];
	const I = '\t\t';
	const c = ( r, x ) => acc( r, x );
	const ce = ( r, x ) => {
		const q = ( nc === 1 ) ? 'q0' : `q${x}`;
		return ( r === 0 ) ? `C[ ${q} ]` : `C[ ${q} + rs${r} ]`;
	};
	const rowsOf = ( f ) => RR.map( ( r ) => I + XX.map( ( x ) => f( r, x ) ).join( ' ' ) ).join( '\n' );
	const loop = ( lo, hi ) => [
		`${I}for ( k = ${lo}, pk = ( ${lo} - kc ) * 4, pbk = ${lo} * sbc; k < ${hi}; k++, pk += 4, pbk += sbc ) {`,
		`${I}\t` + RR.map( ( r ) => `b${r} = B[ rb${r} + pbk ];` ).join( ' ' ),
		`${I}\t` + XX.map( ( x ) => `a${x} = PB[ pk + ${x} ];` ).join( ' ' ),
		RR.map( ( r ) => `${I}\t` + XX.map( ( x ) => `${c( r, x )} += a${x} * b${r};` ).join( ' ' ) ).join( '\n' ),
		`${I}}`
	].join( '\n' );
	const L = [];
	const accs = RR.flatMap( ( r ) => XX.map( ( x ) => c( r, x ) ) );
	const vars = [ ...accs, ...XX.map( ( x ) => `a${x}` ), ...RR.map( ( r ) => `b${r}` ), ...RR.map( ( r ) => `rb${r}` ), ...( nc === 1 ? [ 'q0' ] : XX.map( ( x ) => `q${x}` ) ), 'i', 'k', 'pbk', 'pk' ];
	const what = ( nr === 4 ) ? ( nc === 4 ? 'the 4x4 tiles of C in rows `i0..i1-1` and columns `j..j+3`' : 'the 4x1 tiles of C in rows `i0..i1-1` and column `j`' ) : ( nc === 4 ? 'rows `i0..i1-1` of C, one at a time, in columns `j..j+3`' : 'rows `i0..i1-1` of C, one at a time, in column `j`' );
	L.push( '/**' );
	L.push( `* Accumulates the K-panel \`[kc, kcEnd)\` into ${what} (side = 'right'), in the reference's order.` );
	L.push( '*' );
	L.push( '* ## Notes' );
	L.push( '*' );
	if ( nr === 4 && nc === 4 ) {
		L.push( '* -   Element `(i, j+x)`: `c = beta*C + (alpha*A(j+x,j+x))*B(i,j+x)` (on the first panel), then `c += (alpha*S(k,j+x))*B(i,k)` for `k` ascending, skipping `k = j+x`. `PB` holds `alpha*S(k,j+x)` for the panel, interleaved by `k`, and `PD` the `alpha*A(j+x,j+x)`. The 4x4 diagonal block, where each column skips a different `k`, is straight-line code. C is stored between panels and reloaded, which is exact.' );
	} else {
		L.push( '* -   The same order as `rightTiles`, for the rows or columns left over from the 4x4 tiles.' );
	}
	L.push( '*' );
	L.push( '* @private' );
	L.push( '* @param {Float64Array} B - input matrix' );
	L.push( '* @param {integer} sbr - stride between rows of B' );
	L.push( '* @param {integer} sbc - stride between columns of B' );
	L.push( '* @param {NonNegativeInteger} ob - index offset for B' );
	L.push( '* @param {number} beta - scalar multiplier for C' );
	L.push( '* @param {Float64Array} C - input/output matrix' );
	L.push( '* @param {integer} scr - stride between rows of C' );
	L.push( '* @param {integer} scc - stride between columns of C' );
	L.push( '* @param {NonNegativeInteger} oc - index offset for C' );
	L.push( `* @param {NonNegativeInteger} j - ${nc === 4 ? 'first column of the tile (multiple of 4)' : 'column'}` );
	L.push( '* @param {NonNegativeInteger} kc - panel start (multiple of 4)' );
	L.push( '* @param {NonNegativeInteger} kcEnd - panel end (exclusive)' );
	L.push( `* @param {NonNegativeInteger} i0 - first row${nr === 4 ? ' (multiple of 4)' : ''}` );
	L.push( `* @param {NonNegativeInteger} i1 - end row (exclusive${nr === 4 ? '; `i1 - i0` a multiple of 4' : ''})` );
	L.push( '*/' );
	L.push( `function ${name}( B, sbr, sbc, ob, beta, C, scr, scc, oc, j, kc, kcEnd, i0, i1 ) {` );
	if ( nr === 4 ) L.push( '\t// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).' );
	for ( let s = 0; s < vars.length; s += 16 ) L.push( `\tlet ${vars.slice( s, s + 16 ).join( ', ' )};` );
	L.push( '' );
	L.push( '\tconst bz = ( beta === 0.0 );' );
	L.push( '\tconst first = ( kc === 0 );' );
	if ( nc === 4 ) L.push( '\tconst blk = ( j >= kc && j < kcEnd ); // the diagonal block lies in this panel' );
	L.push( '\tconst hi1 = ( j < kcEnd ) ? j : kcEnd;' );
	L.push( `\tconst lo2 = ( j + ${nc} > kc ) ? j + ${nc} : kc;` );
	for ( const r of RR.slice( 1 ) ) L.push( `\tconst rs${r} = ${r === 1 ? 'scr' : r + ' * scr'};` );
	L.push( '' );
	L.push( `\tfor ( i = i0; i < i1; ${nr === 4 ? 'i += 4' : 'i++'} ) {` );
	L.push( `${I}rb0 = ob + ( i * sbr );` );
	for ( const r of RR.slice( 1 ) ) L.push( `${I}rb${r} = rb${r - 1} + sbr;` );
	L.push( `${I}q0 = oc + ( i * scr ) + ( j * scc );` );
	for ( const x of XX.slice( 1 ) ) L.push( `${I}q${x} = q${x - 1} + scc;` );
	// init: c = BETA*C + (ALPHA*A(J,J))*B(I,J) (no BETA*C when BETA = 0)
	L.push( `${I}if ( first ) {` );
	L.push( `${I}\tif ( bz ) {` );
	for ( const x of XX ) {
		L.push( `${I}\t\tpbk = ( j + ${x} ) * sbc;` );
		L.push( `${I}\t\t` + RR.map( ( r ) => `${c( r, x )} = PD[ ${x} ] * B[ rb${r} + pbk ];` ).join( ' ' ) );
	}
	L.push( `${I}\t} else {` );
	for ( const x of XX ) {
		L.push( `${I}\t\tpbk = ( j + ${x} ) * sbc;` );
		for ( const r of RR ) L.push( `${I}\t\t${c( r, x )} = ( beta * ${ce( r, x )} ) + ( PD[ ${x} ] * B[ rb${r} + pbk ] );` );
	}
	L.push( `${I}\t}` );
	L.push( `${I}} else {` );
	L.push( rowsOf( ( r, x ) => `${c( r, x )} = ${ce( r, x )};` ).replace( /^/gm, '\t' ) );
	L.push( `${I}}` );
	L.push( loop( 'kc', 'hi1' ) );
	if ( nc === 4 ) {
		// k' = 0..3 ascending; element (r, x) takes every k' except x: c += PB(j+k', x) * B(i+r, j+k')
		L.push( `${I}if ( blk ) {` );
		for ( const kp of XX ) {
			if ( kp === 0 ) {
				// The loop above stops at k = hi1 = j, so pbk and pk already point at k = j:
				L.push( `${I}\t// pbk = j*sbc and pk = (j-kc)*4 from the loop above (it stops at k = j)` );
			} else {
				L.push( `${I}\tpbk = ( j + ${kp} ) * sbc;` );
				L.push( `${I}\tpk = ( ( j + ${kp} ) - kc ) * 4;` );
			}
			L.push( `${I}\t` + RR.map( ( r ) => `b${r} = B[ rb${r} + pbk ];` ).join( ' ' ) );
			for ( const x of XX ) {
				if ( x === kp ) continue;
				L.push( `${I}\ta${x} = PB[ pk + ${x} ];` + RR.map( ( r ) => ` ${c( r, x )} += a${x} * b${r};` ).join( '' ) );
			}
		}
		L.push( `${I}}` );
	}
	L.push( loop( 'lo2', 'kcEnd' ) );
	L.push( rowsOf( ( r, x ) => `${ce( r, x )} = ${c( r, x )};` ) );
	L.push( '\t}' );
	L.push( '}' );
	return L.join( '\n' );
}

function tailFn( upper, nc ) {
	XC = ( nc === 1 ) ? [ 0 ] : R4;
	const I = '\t\t';
	const name = ( upper ? 'leftTailUpper' : 'leftTailLower' ) + ( nc === 1 ? 'Col' : '' );
	const L = [];
	L.push( '/**' );
	L.push( `* Accumulates the axpy terms \`c += (alpha*B(l,j+x))*A(i+r,l)\` for \`l = ${upper ? 'lo..hi-1` ascending' : 'hi-1` down to `lo`'} into rows \`i..i+3\` of C, ${nc === 4 ? 'columns `j0..j1-1` (4x4 tiles)' : 'column `j0` (a 4x1 tile)'} (side = 'left', ${upper ? 'upper' : 'lower'} triangle).` );
	L.push( '*' );
	L.push( '* ## Notes' );
	L.push( '*' );
	L.push( `* -   \`PA\` holds \`A(i+r,l)\` interleaved by \`l\` from \`lo\`; \`PB\` holds \`alpha*B(l,j)\` for the K-panel from \`kc\`, ${nc === 4 ? 'four columns interleaved by `l`, each 4-column tile at `(j-jc)*KC`' : 'one column at `(j-jc)*KC`'}. C is stored between panels and reloaded, which is exact.` );
	L.push( '*' );
	L.push( '* @private' );
	L.push( '* @param {Float64Array} C - input/output matrix' );
	L.push( '* @param {integer} scr - stride between rows of C' );
	L.push( '* @param {integer} scc - stride between columns of C' );
	L.push( '* @param {NonNegativeInteger} oc - index offset for C' );
	L.push( '* @param {NonNegativeInteger} i - first row of the tiles (multiple of 4)' );
	L.push( `* @param {NonNegativeInteger} j0 - ${nc === 4 ? 'first column (multiple of 4)' : 'column'}` );
	L.push( `* @param {NonNegativeInteger} j1 - end column (exclusive${nc === 4 ? '; `j1 - j0` a multiple of 4' : ''})` );
	L.push( '* @param {NonNegativeInteger} jc - first column of the panel held in `PB`' );
	L.push( '* @param {NonNegativeInteger} kc - first row of the K-panel held in `PB`' );
	L.push( '* @param {NonNegativeInteger} lo - first l' );
	L.push( '* @param {NonNegativeInteger} hi - end l (exclusive)' );
	L.push( '*/' );
	L.push( `function ${name}( C, scr, scc, oc, i, j0, j1, jc, kc, lo, hi ) {` );
	L.push( '\t// Accumulators are declared first: V8 register allocation is sensitive to declaration order (see bench/dgemm-opt/reports/).' );
	L.push( declare( [ ...R4.flatMap( ( r ) => XC.map( ( x ) => acc( r, x ) ) ), 'a0', 'a1', 'a2', 'a3', ...xvars( 'b' ), ...xvars( 'q' ), 'j', 'l', 'pa', 'pb' ] ) );
	L.push( '' );
	L.push( '\tconst rs1 = scr;' );
	L.push( '\tconst rs2 = 2 * scr;' );
	L.push( '\tconst rs3 = 3 * scr;' );
	L.push( '' );
	L.push( `\tfor ( j = j0; j < j1; j += ${nc} ) {` );
	L.push( `${I}q0 = oc + ( i * scr ) + ( j * scc );` );
	for ( const x of XC.slice( 1 ) ) L.push( `${I}q${x} = q${x - 1} + scc;` );
	L.push( loadTile( I ) );
	if ( upper ) {
		L.push( `${I}for ( l = lo, pa = 0, pb = ( ( j - jc ) * KC ) + ( ( lo - kc ) * ${nc} ); l < hi; l++, pa += 4, pb += ${nc} ) {` );
	} else {
		L.push( `${I}for ( l = hi - 1, pa = ( hi - 1 - lo ) * 4, pb = ( ( j - jc ) * KC ) + ( ( hi - 1 - kc ) * ${nc} ); l >= lo; l--, pa -= 4, pb -= ${nc} ) {` );
	}
	L.push( `${I}\t` + R4.map( ( r ) => `a${r} = PA[ pa${r ? ' + ' + r : ''} ];` ).join( ' ' ) );
	L.push( `${I}\t` + XC.map( ( x ) => `b${x} = PB[ pb${x ? ' + ' + x : ''} ];` ).join( ' ' ) );
	L.push( mac16( I + '\t', 'b', 'a' ) );
	L.push( `${I}}` );
	L.push( storeTile( I ) );
	L.push( '\t}' );
	L.push( '}' );
	return L.join( '\n' );
}

const template = fs.readFileSync( path.join( path.dirname( fileURLToPath( import.meta.url ) ), 'base.template.js' ), 'utf8' );
const generated = [ headFn( true, 4 ), headFn( false, 4 ), headFn( true, 1 ), headFn( false, 1 ), headFn( true, 4, true ), headFn( false, 4, true ), headFn( true, 1, true ), headFn( false, 1, true ), tailFn( true, 4 ), tailFn( false, 4 ), tailFn( true, 1 ), tailFn( false, 1 ), rightGen( 4, 4, 'rightTiles' ), rightGen( 1, 4, 'rightRows' ), rightGen( 4, 1, 'rightCol' ), rightGen( 1, 1, 'rightElem' ) ].join( '\n\n' );
const src = template.replace( '// @@GENERATED@@\n', '// The tile functions below are generated by bench/dsymm-opt/gen-base.mjs.\n\n' + generated + '\n' );
if ( CHECK ) {
	if ( fs.readFileSync( OUT, 'utf8' ) !== src ) {
		console.error( 'dsymm: ' + path.relative( ROOT, OUT ) + ' differs from what bench/dsymm-opt/gen-base.mjs generates; regenerate it with `node bench/dsymm-opt/gen-base.mjs`.' );
		process.exit( 1 );
	}
	console.log( 'dsymm: base.js in sync with its generator' );
} else {
	fs.writeFileSync( OUT, src );
	console.log( 'wrote ' + OUT );
}
