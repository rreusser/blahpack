// Generates the straight-line tile kernels for the reference-order dsymm / zhemm
// prototypes. usage: node gen.mjs d|z  -> prints kernel source to stdout
const kind = process.argv[ 2 ];
const Z = ( kind === 'z' );
const TS = Z ? 2 : 4;
const E = Z ? 2 : 1;
const out = [];
const emit = ( s ) => out.push( s );

const idx = ( l ) => Z ? `( 2 * ${l} )` : `${l}`;
const cv = ( r, x ) => `c${r}${x}`;
const S = ( r, l ) => Z ? { re: `PS[ s${r} + ${idx( l )} ]`, im: `PS[ s${r} + ${idx( l )} + 1 ]` } : { re: `PS[ s${r} + ${l} ]` };
const Bl = ( x, l ) => Z ? { re: `Bv[ bx${x} + ( ${l} * sb1 ) ]`, im: `Bv[ bx${x} + ( ${l} * sb1 ) + 1 ]` } : { re: `Bv[ bx${x} + ( ${l} * sb1 ) ]` };
const PXl = ( x, l ) => Z ? { re: `PX[ pxa + ( ${l} * ${2 * TS} ) + ${2 * x} ]`, im: `PX[ pxa + ( ${l} * ${2 * TS} ) + ${( 2 * x ) + 1} ]` } : { re: `PX[ pxa + ( ${l} * ${TS} ) + ${x} ]` };
const Br = ( r, k ) => Z ? { re: `Bv[ rb${r} + ( ${k} * sb2 ) ]`, im: `Bv[ rb${r} + ( ${k} * sb2 ) + 1 ]` } : { re: `Bv[ rb${r} + ( ${k} * sb2 ) ]` };
const Cl = ( r, x ) => Z ? { re: `Cv[ pc + rs${r} + cs${x} ]`, im: `Cv[ pc + rs${r} + cs${x} + 1 ]` } : { re: `Cv[ pc + rs${r} + cs${x} ]` };
const loc = ( name ) => Z ? { re: `${name}R`, im: `${name}I` } : { re: name };

function mac( acc, X, Y ) {
	if ( !Z ) return `${acc} += ${X.re} * ${Y.re};`;
	return `${acc}R += ( ${X.re} * ${Y.re} ) - ( ${X.im} * ${Y.im} ); ${acc}I += ( ${X.re} * ${Y.im} ) + ( ${X.im} * ${Y.re} );`;
}
function set( dst, src ) {
	return Z ? `${dst.re} = ${src.re}; ${dst.im} = ${src.im};` : `${dst.re} = ${src.re};`;
}
const accDecl = () => {
	const v = [];
	for ( let r = 0; r < TS; r++ ) for ( let x = 0; x < TS; x++ ) { if ( Z ) v.push( cv( r, x ) + 'R', cv( r, x ) + 'I' ); else v.push( cv( r, x ) ); }
	return v;
};
const zeroAll = () => { const s = []; for ( let r = 0; r < TS; r++ ) for ( let x = 0; x < TS; x++ ) s.push( Z ? `${cv( r, x )}R = 0.0; ${cv( r, x )}I = 0.0;` : `${cv( r, x )} = 0.0;` ); return s.join( ' ' ); };
const storeAll = () => { const s = []; for ( let r = 0; r < TS; r++ ) for ( let x = 0; x < TS; x++ ) s.push( set( Cl( r, x ), loc( cv( r, x ) ) ) ); return s.join( '\n\t\t' ); };
const loadVars = [];
for ( let k = 0; k < TS; k++ ) { if ( Z ) loadVars.push( `a${k}R`, `a${k}I`, `b${k}R`, `b${k}I` ); else loadVars.push( `a${k}`, `b${k}` ); }

// Long loop body: X(x, l) loaded into b{x}, S(r,l) into a{r}, c{r}{x} += b{x}*a{r}
function loopBody( Xfn ) {
	const s = [];
	for ( let x = 0; x < TS; x++ ) s.push( set( loc( `b${x}` ), Xfn( x, 'l' ) ) );
	for ( let r = 0; r < TS; r++ ) s.push( set( loc( `a${r}` ), S( r, 'l' ) ) );
	for ( let r = 0; r < TS; r++ ) for ( let x = 0; x < TS; x++ ) s.push( mac( cv( r, x ), loc( `b${x}` ), loc( `a${r}` ) ) );
	return s.join( '\n\t\t\t' );
}

function combine() {
	// c = BETA*C + (TEMP1)*DIAG + ALPHA*c, TEMP1 = PX(R,x) (alpha*B), DIAG = S(r,R)
	const zb = [];
	const nb = [];
	for ( let r = 0; r < TS; r++ ) {
		for ( let x = 0; x < TS; x++ ) {
			const c = cv( r, x );
			const p = PXl( x, `( i + ${r} )` );
			const d = S( r, `( i + ${r} )` ).re;
			const C = Cl( r, x );
			if ( !Z ) {
				zb.push( `${c} = ( ${p.re} * ${d} ) + ( alpha * ${c} );` );
				nb.push( `${c} = ( ( beta * ${C.re} ) + ( ${p.re} * ${d} ) ) + ( alpha * ${c} );` );
			} else {
				const pre = `pR = ${p.re}; pI = ${p.im}; dd = ${d}; vR = mixed.rmulRe( dd, pR, pI ); vI = mixed.rmulIm( dd, pR, pI ); tR = ( aR * ${c}R ) - ( aI * ${c}I ); tI = ( aR * ${c}I ) + ( aI * ${c}R );`;
				zb.push( `${pre} ${c}R = vR + tR; ${c}I = vI + tI;` );
				nb.push( `${pre} xR = ${C.re}; xI = ${C.im}; ${c}R = ( ( ( bR * xR ) - ( bI * xI ) ) + vR ) + tR; ${c}I = ( ( ( bR * xI ) + ( bI * xR ) ) + vI ) + tI;` );
			}
		}
	}
	return `if ( bz ) {\n\t\t\t${zb.join( '\n\t\t\t' )}\n\t\t} else {\n\t\t\t${nb.join( '\n\t\t\t' )}\n\t\t}`;
}

const scal = Z ? 'aR, aI, bR, bI' : 'alpha, beta';
const tmpVars = Z ? [ 'pR', 'pI', 'dd', 'vR', 'vI', 'tR', 'tI', 'xR', 'xI' ] : [ 'v' ];
const bzExpr = Z ? '( bR === 0.0 && bI === 0.0 )' : '( beta === 0.0 )';

function leftFn( upper ) {
	const name = upper ? 'leftUpperTiles' : 'leftLowerTiles';
	emit( `// Rows i..i+${TS - 1} of C, column tiles j0..j1 (step ${TS}); ${upper ? 'upper' : 'lower'} triangle, side = 'left'.` );
	emit( `function ${name}( PS, ld, Bv, sb1, sb2, ob, PX, M, ${scal}, Cv, sc1, sc2, oc, i, j0, j1 ) {` );
	emit( `\tlet ${accDecl().join( ', ' )};` );
	emit( `\tlet ${loadVars.join( ', ' )};` );
	emit( `\tlet ${tmpVars.join( ', ' )}, l, j, jt, pxa, pc, ${[ ...Array( TS ).keys() ].map( ( x ) => 'bx' + x ).join( ', ' )};` );
	emit( `\tconst bz = ${bzExpr};` );
	for ( let r = 0; r < TS; r++ ) emit( `\tconst s${r} = ${r} * ld;` );
	for ( let r = 0; r < TS; r++ ) emit( `\tconst rs${r} = ${r} * sc1;` );
	for ( let x = 0; x < TS; x++ ) emit( `\tconst cs${x} = ${x} * sc2;` );
	emit( `\tfor ( j = j0, jt = 0; j < j1; j += ${TS}, jt++ ) {` );
	emit( `\t\tpxa = jt * ${TS * E} * M;` );
	emit( `\t\tpc = oc + ( i * sc1 ) + ( j * sc2 );` );
	for ( let x = 0; x < TS; x++ ) emit( `\t\tbx${x} = ob + ( ( j + ${x} ) * sb2 );` );
	emit( `\t\t${zeroAll()}` );
	const blockDot = [];
	const blockAxpy = [];
	if ( upper ) {
		for ( let r = 1; r < TS; r++ ) for ( let l = 0; l < r; l++ ) for ( let x = 0; x < TS; x++ ) blockDot.push( mac( cv( r, x ), Bl( x, `( i + ${l} )` ), S( r, `( i + ${l} )` ) ) );
		for ( let r = 0; r < TS - 1; r++ ) for ( let l = r + 1; l < TS; l++ ) for ( let x = 0; x < TS; x++ ) blockAxpy.push( mac( cv( r, x ), PXl( x, `( i + ${l} )` ), S( r, `( i + ${l} )` ) ) );
		emit( `\t\tfor ( l = 0; l < i; l++ ) {\n\t\t\t${loopBody( Bl )}\n\t\t}` );
		emit( `\t\t${blockDot.join( '\n\t\t' )}` );
		emit( `\t\t${combine()}` );
		emit( `\t\t${blockAxpy.join( '\n\t\t' )}` );
		emit( `\t\tfor ( l = i + ${TS}; l < M; l++ ) {\n\t\t\t${loopBody( PXl )}\n\t\t}` );
	} else {
		for ( let r = 0; r < TS - 1; r++ ) for ( let l = r + 1; l < TS; l++ ) for ( let x = 0; x < TS; x++ ) blockDot.push( mac( cv( r, x ), Bl( x, `( i + ${l} )` ), S( r, `( i + ${l} )` ) ) );
		for ( let r = 1; r < TS; r++ ) for ( let l = r - 1; l >= 0; l-- ) for ( let x = 0; x < TS; x++ ) blockAxpy.push( mac( cv( r, x ), PXl( x, `( i + ${l} )` ), S( r, `( i + ${l} )` ) ) );
		emit( `\t\t${blockDot.join( '\n\t\t' )}` );
		emit( `\t\tfor ( l = i + ${TS}; l < M; l++ ) {\n\t\t\t${loopBody( Bl )}\n\t\t}` );
		emit( `\t\t${combine()}` );
		emit( `\t\t${blockAxpy.join( '\n\t\t' )}` );
		emit( `\t\tfor ( l = i - 1; l >= 0; l-- ) {\n\t\t\t${loopBody( PXl )}\n\t\t}` );
	}
	emit( `\t\t${storeAll()}` );
	emit( '\t}' );
	emit( '}\n' );
}

function rightFn() {
	// c{r}{x} is C(i+r, j+x); PS row x is TEMP1 = alpha*A(k, j+x) over k (diagonal: alpha*DBLE(A(j+x,j+x)))
	emit( `// Column tile j..j+${TS - 1} of C, row tiles 0..i1 (step ${TS}); side = 'right'.` );
	emit( `function rightTiles( PS, ld, Bv, sb1, sb2, ob, N, ${scal}, Cv, sc1, sc2, oc, j, i1 ) {` );
	emit( `\tlet ${accDecl().join( ', ' )};` );
	emit( `\tlet ${loadVars.join( ', ' )};` );
	emit( `\tlet ${tmpVars.join( ', ' )}, l, i, pc, ${[ ...Array( TS ).keys() ].map( ( x ) => 'rb' + x ).join( ', ' )};` );
	emit( `\tconst bz = ${bzExpr};` );
	for ( let r = 0; r < TS; r++ ) emit( `\tconst s${r} = ${r} * ld;` );
	for ( let r = 0; r < TS; r++ ) emit( `\tconst rs${r} = ${r} * sc1;` );
	for ( let x = 0; x < TS; x++ ) emit( `\tconst cs${x} = ${x} * sc2;` );
	emit( `\tfor ( i = 0; i < i1; i += ${TS} ) {` );
	emit( `\t\tpc = oc + ( i * sc1 ) + ( j * sc2 );` );
	for ( let r = 0; r < TS; r++ ) emit( `\t\trb${r} = ob + ( ( i + ${r} ) * sb1 );` );
	// init
	for ( let r = 0; r < TS; r++ ) {
		for ( let x = 0; x < TS; x++ ) {
			const c = cv( r, x );
			const p = S( x, `( j + ${x} )` );
			const b = Br( r, `( j + ${x} )` );
			const C = Cl( r, x );
			if ( !Z ) {
				emit( `\t\tv = ${p.re} * ${b.re}; ${c} = bz ? v : ( beta * ${C.re} ) + v;` );
			} else {
				emit( `\t\tpR = ${p.re}; pI = ${p.im}; xR = ${b.re}; xI = ${b.im}; vR = ( pR * xR ) - ( pI * xI ); vI = ( pR * xI ) + ( pI * xR );` );
				emit( `\t\tif ( bz ) { ${c}R = vR; ${c}I = vI; } else { xR = ${C.re}; xI = ${C.im}; ${c}R = ( ( bR * xR ) - ( bI * xI ) ) + vR; ${c}I = ( ( bR * xI ) + ( bI * xR ) ) + vI; }` );
			}
		}
	}
	// long loop: c{r}{x} += PS(x,k) * B(i+r,k): reuse loopBody with roles swapped (a = S rows indexed by x, b = B rows by r)
	const body = () => {
		const s = [];
		for ( let r = 0; r < TS; r++ ) s.push( set( loc( `b${r}` ), Br( r, 'l' ) ) );
		for ( let x = 0; x < TS; x++ ) s.push( set( loc( `a${x}` ), S( x, 'l' ) ) );
		for ( let r = 0; r < TS; r++ ) for ( let x = 0; x < TS; x++ ) s.push( mac( cv( r, x ), loc( `a${x}` ), loc( `b${r}` ) ) );
		return s.join( '\n\t\t\t' );
	};
	emit( `\t\tfor ( l = 0; l < j; l++ ) {\n\t\t\t${body()}\n\t\t}` );
	for ( let x = 0; x < TS; x++ ) for ( let k = 0; k < TS; k++ ) if ( k !== x ) for ( let r = 0; r < TS; r++ ) emit( `\t\t${mac( cv( r, x ), S( x, `( j + ${k} )` ), Br( r, `( j + ${k} )` ) )}` );
	emit( `\t\tfor ( l = j + ${TS}; l < N; l++ ) {\n\t\t\t${body()}\n\t\t}` );
	emit( `\t\t${storeAll()}` );
	emit( '\t}' );
	emit( '}\n' );
}

leftFn( true );
leftFn( false );
rightFn();
console.log( out.join( '\n' ) );
