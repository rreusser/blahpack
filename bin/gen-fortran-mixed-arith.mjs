#!/usr/bin/env node

/**
* Generator: data/fortran-mixed-arith.json, every operation in a reference
* COMPLEX*16 routine where gfortran's complex arithmetic and a componentwise
* translation can differ in the sign of a zero or an Inf/NaN (ticket 0152).
*
* gfortran converts a real or integer operand of a complex operation to
* `( r, +0 )` and evaluates the full complex operation, so:
*
*   kind   Fortran              gfortran                  componentwise
*   mul    R*Z, Z*R             ( x*R - y*0, x*0 + y*R )   ( x*R, y*R )
*   div    Z/R                  Smith with ( R, +0 )       ( x/R, y/R )
*   rdiv   R/Z                  Smith with ( R, +0 )       -
*   radd   R+Z, Z+R             ( R + x, 0 + y )           ( R + x, y )
*   rsub   R-Z                  ( R - x, 0 - y )           ( R - x, -y )
*   kadd   K+Z, Z+K             ( a + x, 0 + y )           ( a + x, y )
*   ksub   K-Z                  ( a - x, 0 - y )           ( a - x, -y )
*   kmul   K*Z, Z*K             ( a*x - 0*y, a*y + 0*x )   ( a*x, a*y )
*
* where K is a complex PARAMETER whose imaginary part is zero (CONE, CZERO,
* ...). `Z - R` and `Z - K` are omitted: `y - 0` is `y` for every `y`.
*
* Each entry records the source line, the kind, and the statement text; the
* sweep (ticket 0152) checks each one against its translation. Developer-time
* only: needs the Fortran sources (bin/fetch-reference.sh).
*
*   node bin/gen-fortran-mixed-arith.mjs           regenerate the file
*   node bin/gen-fortran-mixed-arith.mjs --check   exit 1 if it is out of date
*   node bin/gen-fortran-mixed-arith.mjs --print <routine>   list one routine's sites
*/

import fs from 'node:fs';
import path from 'node:path';
import { createRequire } from 'node:module';

const require = createRequire( import.meta.url );
const REF = require( './lib/reference.cjs' );
const ROOT = path.resolve( path.dirname( new URL( import.meta.url ).pathname ), '..' );
const OUT = path.join( ROOT, 'data', 'fortran-mixed-arith.json' );

// Types: R real, C complex, I integer, L logical, S character, ? unknown.
const INTRINSICS = {
	'DBLE': 'R', 'DIMAG': 'R', 'AIMAG': 'R', 'DREAL': 'R', 'REAL': 'R',
	'DABS': 'R', 'DSIGN': 'R', 'SIGN': 'R', 'ATAN2': 'R', 'DATAN2': 'R',
	'EPSILON': 'R', 'HUGE': 'R', 'TINY': 'R', 'HYPOT': 'R', 'DMAX1': 'R', 'DMIN1': 'R',
	'DCMPLX': 'C', 'CMPLX': 'C', 'DCONJG': 'C', 'CONJG': 'C',
	'INT': 'I', 'NINT': 'I', 'IDNINT': 'I', 'LEN': 'I', 'MAX0': 'I', 'MIN0': 'I',
	'ICHAR': 'I', 'DIGITS': 'I', 'RADIX': 'I', 'MAXEXPONENT': 'I', 'MINEXPONENT': 'I',
	'EXPONENT': 'I', 'LEN_TRIM': 'I', 'SIZE': 'I',
	'CHAR': 'S',
	'PRESENT': 'L', 'ISNAN': 'L'
};
// Result has the (promoted) type of the arguments.
const GENERIC = new Set([ 'ABS', 'SQRT', 'DSQRT', 'MAX', 'MIN', 'EXP', 'LOG', 'LOG10', 'COS', 'SIN', 'TAN', 'ATAN', 'ACOS', 'ASIN', 'MOD', 'DEXP', 'DLOG', 'COSH', 'SINH', 'TANH', 'SCALE', 'FRACTION' ]);

function joinStatements( text, free ) {
	const out = [];
	let cur = null;
	const lines = text.split( '\n' );
	for ( let i = 0; i < lines.length; i++ ) {
		const raw = lines[ i ];
		if ( free ) {
			if ( /^\s*!/.test( raw ) || /^\s*$/.test( raw ) ) {
				continue;
			}
			let s = stripComment( raw );
			let cont = false;
			if ( /&\s*$/.test( s ) ) {
				s = s.replace( /&\s*$/, '' );
				cont = true;
			}
			s = s.replace( /^\s*&/, '' );
			if ( cur && cur.cont ) {
				cur.text += ' ' + s;
				cur.cont = cont;
			} else {
				cur = { 'line': i + 1, 'text': s, 'cont': cont };
				out.push( cur );
			}
			continue;
		}
		// Comments, blank lines and preprocessor lines (zhetrd_hb2st.F's #if defined(_OPENMP)).
		if ( /^[*cC!#]/.test( raw ) || /^\s*$/.test( raw ) || /^\s*!/.test( raw ) ) {
			continue;
		}
		if ( raw.length > 5 && raw[ 5 ] !== ' ' && raw[ 5 ] !== '0' && cur ) {
			cur.text += ' ' + stripComment( raw.slice( 6 ) );
			continue;
		}
		cur = { 'line': i + 1, 'label': raw.slice( 0, 5 ).trim(), 'text': stripComment( raw.slice( 6 ) ) };
		out.push( cur );
	}
	return out;
}

function stripComment( s ) {
	let q = null;
	for ( let i = 0; i < s.length; i++ ) {
		const c = s[ i ];
		if ( q ) {
			if ( c === q ) {
				q = null;
			}
		} else if ( c === '\'' || c === '"' ) {
			q = c;
		} else if ( c === '!' ) {
			return s.slice( 0, i );
		}
	}
	return s;
}

const TOKEN = /\s*(?:(\d+\.(?![A-Za-z]{2,5}\.)\d*(?:[EeDd][+-]?\d+)?(?:_\w+)?|\.\d+(?:[EeDd][+-]?\d+)?(?:_\w+)?|\d+[EeDd][+-]?\d+(?:_\w+)?)|(\d+(?:_\w+)?)|(\.(?:EQ|NE|LT|LE|GT|GE|AND|OR|NOT|EQV|NEQV|TRUE|FALSE)\.)|([A-Za-z]\w*)|('(?:[^']|'')*'|"[^"]*")|(\(\/|\/\)|\*\*|\/\/|==|\/=|<=|>=|=>|::|[-+*\/(),=<>:%]))/giy;

function tokenize( s ) {
	// ".AND ." (zgelq) is .AND.
	s = s.replace( /\.\s*(EQ|NE|LT|LE|GT|GE|AND|OR|NOT|EQV|NEQV|TRUE|FALSE)\s*\./gi, '.$1.' );
	const toks = [];
	TOKEN.lastIndex = 0;
	let m;
	let last = 0;
	while ( ( m = TOKEN.exec( s ) ) !== null ) {
		last = TOKEN.lastIndex;
		if ( m[ 1 ] ) {
			toks.push({ 't': 'num', 'v': m[ 1 ], 'type': 'R' });
		} else if ( m[ 2 ] ) {
			toks.push({ 't': 'num', 'v': m[ 2 ], 'type': 'I' });
		} else if ( m[ 3 ] ) {
			toks.push({ 't': 'op', 'v': m[ 3 ].toUpperCase() });
		} else if ( m[ 4 ] ) {
			toks.push({ 't': 'id', 'v': m[ 4 ].toUpperCase() });
		} else if ( m[ 5 ] ) {
			toks.push({ 't': 'str', 'v': m[ 5 ] });
		} else {
			toks.push({ 't': 'op', 'v': m[ 6 ] });
		}
	}
	if ( s.slice( last ).trim() ) {
		return null;
	}
	return toks;
}

function promote( a, b ) {
	if ( a === 'C' || b === 'C' ) {
		return 'C';
	}
	if ( a === 'R' || b === 'R' ) {
		return 'R';
	}
	if ( a === 'I' && b === 'I' ) {
		return 'I';
	}
	return '?';
}

// Expression parser and typer over a token list; records mixed operations.
function Parser( toks, env, sink ) {
	this.toks = toks;
	this.i = 0;
	this.env = env;
	this.sink = sink;
}
Parser.prototype.peek = function peek() {
	return this.toks[ this.i ];
};
Parser.prototype.isOp = function isOp( v ) {
	const t = this.toks[ this.i ];
	return t && t.t === 'op' && t.v === v;
};
Parser.prototype.expect = function expect( v ) {
	if ( !this.isOp( v ) ) {
		throw new Error( 'expected ' + v );
	}
	this.i++;
};
const PREC = {
	'.EQV.': 1, '.NEQV.': 1, '.OR.': 2, '.AND.': 3,
	'.EQ.': 5, '.NE.': 5, '.LT.': 5, '.LE.': 5, '.GT.': 5, '.GE.': 5, '==': 5, '/=': 5, '<': 5, '<=': 5, '>': 5, '>=': 5,
	'//': 6, '+': 7, '-': 7, '*': 8, '/': 8, '**': 10
};
Parser.prototype.expr = function expr( minPrec ) {
	let left;
	const t = this.peek();
	if ( t && t.t === 'op' && t.v === '.NOT.' ) {
		this.i++;
		this.expr( 4 );
		left = { 'type': 'L' };
	} else if ( t && t.t === 'op' && ( t.v === '-' || t.v === '+' ) ) {
		this.i++;
		const o = this.expr( 9 );
		left = { 'type': o.type, 'neg': t.v === '-', 'kconst': null };
	} else {
		left = this.primary();
	}
	for ( ;; ) {
		const op = this.peek();
		if ( !op || op.t !== 'op' || PREC[ op.v ] === void 0 || PREC[ op.v ] < minPrec ) {
			return left;
		}
		const p = PREC[ op.v ];
		this.i++;
		// ** is right-associative; a leading unary minus binds looser than ** in Fortran, accepted as-is.
		const right = this.expr( op.v === '**' ? p : p + 1 );
		left = this.binary( op.v, left, right );
	}
};
Parser.prototype.binary = function binary( op, a, b ) {
	if ( PREC[ op ] <= 5 ) {
		return { 'type': 'L' };
	}
	if ( op === '//' ) {
		return { 'type': 'S' };
	}
	const real = ( x ) => x.type === 'R' || x.type === 'I';
	let kind = null;
	if ( op === '*' && ( ( real( a ) && b.type === 'C' ) || ( a.type === 'C' && real( b ) ) ) ) {
		kind = 'mul';
	} else if ( op === '/' && a.type === 'C' && real( b ) ) {
		kind = 'div';
	} else if ( op === '/' && real( a ) && b.type === 'C' ) {
		kind = 'rdiv';
	} else if ( op === '+' && ( ( real( a ) && b.type === 'C' ) || ( a.type === 'C' && real( b ) ) ) ) {
		kind = 'radd';
	} else if ( op === '-' && real( a ) && b.type === 'C' ) {
		kind = 'rsub';
	} else if ( a.type === 'C' && b.type === 'C' && ( a.kzero || b.kzero ) ) {
		if ( op === '+' ) {
			kind = 'kadd';
		} else if ( op === '-' && a.kzero ) {
			kind = 'ksub';
		} else if ( op === '*' ) {
			kind = 'kmul';
		}
	}
	if ( kind ) {
		this.sink( kind );
	}
	if ( op === '**' ) {
		return { 'type': a.type === 'C' || b.type === 'C' ? 'C' : promote( a.type, b.type ) };
	}
	return { 'type': promote( a.type, b.type ) };
};
Parser.prototype.args = function args() {
	const out = [];
	this.expect( '(' );
	if ( this.isOp( ')' ) ) {
		this.i++;
		return out;
	}
	for ( ;; ) {
		const t = this.toks[ this.i ];
		const n = this.toks[ this.i + 1 ];
		// Keyword argument ( KIND = WP ).
		if ( t && t.t === 'id' && n && n.t === 'op' && n.v === '=' ) {
			this.i += 2;
		}
		if ( this.isOp( ':' ) ) {
			this.i++;
			out.push({ 'type': 'I' });
			if ( !this.isOp( ',' ) && !this.isOp( ')' ) ) {
				this.expr( 0 );
			}
		} else {
			out.push( this.expr( 0 ) );
			if ( this.isOp( ':' ) ) {
				this.i++;
				if ( !this.isOp( ',' ) && !this.isOp( ')' ) ) {
					this.expr( 0 );
				}
			}
		}
		if ( this.isOp( ',' ) ) {
			this.i++;
			continue;
		}
		this.expect( ')' );
		return out;
	}
};
Parser.prototype.primary = function primary() {
	const t = this.peek();
	if ( !t ) {
		throw new Error( 'unexpected end' );
	}
	this.i++;
	if ( t.t === 'num' ) {
		return { 'type': t.type, 'value': t.v };
	}
	if ( t.t === 'str' ) {
		return { 'type': 'S' };
	}
	if ( t.t === 'op' && ( t.v === '.TRUE.' || t.v === '.FALSE.' ) ) {
		return { 'type': 'L' };
	}
	if ( t.t === 'op' && t.v === '(/' ) {
		while ( !this.isOp( '/)' ) ) {
			this.expr( 0 );
			if ( this.isOp( ',' ) ) {
				this.i++;
			}
		}
		this.i++;
		return { 'type': '?' };
	}
	if ( t.t === 'op' && t.v === '(' ) {
		const a = this.expr( 0 );
		if ( this.isOp( ',' ) ) {
			// Complex literal ( re, im ).
			this.i++;
			const b = this.expr( 0 );
			this.expect( ')' );
			return { 'type': 'C', 'kzero': isZero( b ) };
		}
		this.expect( ')' );
		return a;
	}
	if ( t.t !== 'id' ) {
		throw new Error( 'unexpected ' + t.v );
	}
	const name = t.v;
	const decl = this.env.types[ name ];
	if ( this.isOp( '(' ) ) {
		const args = this.args();
		while ( this.isOp( '%' ) ) {
			this.i += 2;
		}
		if ( decl ) {
			return { 'type': decl };
		}
		if ( name === 'REAL' || name === 'DBLE' ) {
			return { 'type': 'R' };
		}
		if ( name === 'CMPLX' || name === 'DCMPLX' ) {
			// DCMPLX( R ) and DCMPLX( R, 0 ) are ( R, +0 ), which a complex
			// operation then uses like a zero-imaginary PARAMETER (`VEC*DCMPLX( S )`).
			return { 'type': 'C', 'kzero': ( args.length === 1 && args[ 0 ].type !== 'C' ) || ( args.length === 2 && isZero( args[ 1 ] ) ) };
		}
		if ( INTRINSICS[ name ] ) {
			return { 'type': INTRINSICS[ name ] };
		}
		if ( GENERIC.has( name ) ) {
			let ty = args.length ? args[ 0 ].type : '?';
			for ( let k = 1; k < args.length; k++ ) {
				ty = promote( ty, args[ k ].type );
			}
			if ( name === 'ABS' && ty === 'C' ) {
				ty = 'R';
			}
			return { 'type': ty };
		}
		return { 'type': '?' };
	}
	if ( decl ) {
		return { 'type': decl, 'kzero': !!this.env.kzero[ name ], 'name': name };
	}
	return { 'type': '?' };
};

function isZero( node ) {
	return node && typeof node.value === 'string' && /^(?:0*\.?0*)(?:[EeDd][+-]?\d+)?(?:_\w+)?$/.test( node.value ) && !node.neg;
}

const TYPE_DECL = /^\s*(DOUBLE\s+PRECISION|DOUBLE\s+COMPLEX|COMPLEX\s*\*\s*16|COMPLEX\s*\(\s*(?:KIND\s*=\s*)?\w+\s*\)|COMPLEX|REAL\s*\(\s*(?:KIND\s*=\s*)?\w+\s*\)|REAL\s*\*\s*8|REAL|INTEGER(?:\s*\(\s*\w+\s*\))?|LOGICAL|CHARACTER(?:\s*\*\s*(?:\d+|\(\s*\*\s*\)))?(?:\s*\([^)]*\))?)(?!\w)(.*)$/i;

function declType( kw ) {
	const k = kw.toUpperCase().replace( /\s+/g, '' );
	if ( k.startsWith( 'DOUBLEPRECISION' ) || k.startsWith( 'REAL' ) ) {
		return 'R';
	}
	if ( k.startsWith( 'COMPLEX' ) || k.startsWith( 'DOUBLECOMPLEX' ) ) {
		return 'C';
	}
	if ( k.startsWith( 'INTEGER' ) ) {
		return 'I';
	}
	if ( k.startsWith( 'LOGICAL' ) ) {
		return 'L';
	}
	return 'S';
}

// Splits at top-level commas.
function splitTop( s ) {
	const out = [];
	let depth = 0;
	let start = 0;
	for ( let i = 0; i < s.length; i++ ) {
		const c = s[ i ];
		if ( c === '(' ) {
			depth++;
		} else if ( c === ')' ) {
			depth--;
		} else if ( c === ',' && depth === 0 ) {
			out.push( s.slice( start, i ) );
			start = i + 1;
		}
	}
	out.push( s.slice( start ) );
	return out;
}

function analyze( file ) {
	const free = /\.f90$/i.test( file );
	const stmts = joinStatements( fs.readFileSync( file, 'utf8' ), free );
	const env = { 'types': {}, 'kzero': {} };
	const exec = [];
	const params = [];
	for ( const st of stmts ) {
		const text = st.text;
		const m = text.match( TYPE_DECL );
		if ( m && !/^\s*\w+\s*\(.*\)\s*=/.test( text.replace( TYPE_DECL, '$2' ) ) && !/\bFUNCTION\b/i.test( m[ 2 ] ) ) {
			const ty = declType( m[ 1 ] );
			let rest = m[ 2 ];
			let isParam = false;
			if ( rest.includes( '::' ) ) {
				const attrs = rest.slice( 0, rest.indexOf( '::' ) );
				isParam = /PARAMETER/i.test( attrs );
				rest = rest.slice( rest.indexOf( '::' ) + 2 );
			}
			for ( const part of splitTop( rest ) ) {
				const nm = part.trim().match( /^([A-Za-z]\w*)/ );
				if ( nm ) {
					env.types[ nm[ 1 ].toUpperCase() ] = ty;
					if ( isParam && part.includes( '=' ) ) {
						params.push( part );
					}
				}
			}
			continue;
		}
		const fm = text.match( /^\s*(DOUBLE\s+PRECISION|COMPLEX\s*\*\s*16|COMPLEX\s*\(\s*\w+\s*\)|REAL\s*\(\s*\w+\s*\)|INTEGER|LOGICAL)\s+(?:RECURSIVE\s+)?FUNCTION\s+(\w+)/i );
		if ( fm ) {
			env.types[ fm[ 2 ].toUpperCase() ] = declType( fm[ 1 ] );
			continue;
		}
		const pm = text.match( /^\s*PARAMETER\s*\((.*)\)\s*$/i );
		if ( pm ) {
			params.push( ...splitTop( pm[ 1 ] ) );
			continue;
		}
		if ( /^\s*(SUBROUTINE|RECURSIVE|PURE|ELEMENTAL|IMPLICIT|EXTERNAL|INTRINSIC|DATA|SAVE|COMMON|EQUIVALENCE|USE|END|CONTAINS|MODULE|PROGRAM|FORMAT|INCLUDE)\b/i.test( text ) ) {
			continue;
		}
		exec.push( st );
	}
	for ( const p of params ) {
		const eq = p.indexOf( '=' );
		const name = p.slice( 0, eq ).trim().toUpperCase();
		const toks = tokenize( p.slice( eq + 1 ) );
		if ( !toks ) {
			continue;
		}
		try {
			const node = new Parser( toks, env, () => {} ).expr( 0 );
			if ( env.types[ name ] === 'C' && node.kzero ) {
				env.kzero[ name ] = true;
			}
		} catch ( e ) {
			// A PARAMETER the parser does not follow is not a complex zero-imag constant.
		}
	}
	const sites = [];
	const unparsed = [];
	for ( const st of exec ) {
		const kinds = [];
		const sink = ( k ) => kinds.push( k );
		const ok = statement( st.text, env, sink );
		if ( !ok ) {
			unparsed.push( st.line );
		}
		if ( kinds.length ) {
			sites.push({ 'line': st.line, 'kinds': kinds, 'text': st.text.trim().replace( /\s+/g, ' ' ) });
		}
	}
	return { sites, unparsed };
}

// Analyzes one executable statement; false if it could not be parsed.
function statement( text, env, sink ) {
	const toks = tokenize( text );
	if ( !toks || toks.length === 0 ) {
		return !!toks;
	}
	return stmtToks( toks, env, sink );
}

function stmtToks( toks, env, sink ) {
	const p = new Parser( toks, env, sink );
	const first = toks[ 0 ];
	try {
		if ( first.t === 'id' && first.v === 'ELSE' ) {
			p.i = 1;
			if ( p.peek() && p.peek().v === 'IF' ) {
				p.i++;
				p.expect( '(' );
				p.expr( 0 );
				p.expect( ')' );
			}
			return true;
		}
		if ( first.t === 'id' && ( first.v === 'IF' || first.v === 'ELSEIF' ) && toks[ 1 ] && toks[ 1 ].v === '(' ) {
			p.i = 1;
			p.expect( '(' );
			p.expr( 0 );
			p.expect( ')' );
			const rest = toks.slice( p.i );
			if ( rest.length === 0 || ( rest.length === 1 && rest[ 0 ].v === 'THEN' ) ) {
				return true;
			}
			// Arithmetic IF: IF ( e ) 10, 20, 30.
			if ( rest[ 0 ].t === 'num' ) {
				return true;
			}
			return stmtToks( rest, env, sink );
		}
		if ( first.t === 'id' && first.v === 'CALL' ) {
			p.i = 2;
			if ( p.isOp( '(' ) ) {
				p.args();
			}
			return true;
		}
		if ( first.t === 'id' && first.v === 'DO' ) {
			p.i = 1;
			if ( p.peek() && p.peek().t === 'num' ) {
				p.i++;
			}
			if ( p.isOp( ',' ) ) {
				p.i++;
			}
			if ( p.peek() && p.peek().v === 'WHILE' ) {
				p.i++;
				p.expect( '(' );
				p.expr( 0 );
				p.expect( ')' );
				return true;
			}
			if ( !p.peek() ) {
				return true;
			}
			p.i++;
			p.expect( '=' );
			p.expr( 0 );
			while ( p.isOp( ',' ) ) {
				p.i++;
				p.expr( 0 );
			}
			return true;
		}
		if ( first.t === 'id' && /^(SELECT|CASE)$/.test( first.v ) && toks[ 1 ] && toks[ 1 ].v === '(' ) {
			p.i = 1;
			p.args();
			return true;
		}
		// Assignment: the first top-level '='.
		let depth = 0;
		for ( let k = 0; k < toks.length; k++ ) {
			const t = toks[ k ];
			if ( t.t === 'op' && t.v === '(' ) {
				depth++;
			} else if ( t.t === 'op' && t.v === ')' ) {
				depth--;
			} else if ( depth === 0 && t.t === 'op' && t.v === '=' ) {
				const lhs = new Parser( toks.slice( 0, k ), env, sink );
				lhs.primary();
				p.i = k + 1;
				p.expr( 0 );
				return p.i === toks.length;
			}
		}
		// RETURN, GO TO, CONTINUE, STOP, WRITE, CYCLE, EXIT and the like.
		return true;
	} catch ( e ) {
		return false;
	}
}

function generate() {
	const out = {};
	let unparsed = 0;
	for ( const dir of [ REF.SRC, REF.BLAS ] ) {
		for ( const f of fs.readdirSync( dir ).filter( ( x ) => /^z.*\.(f|f90)$/i.test( x ) ) ) {
			const r = analyze( path.join( dir, f ) );
			unparsed += r.unparsed.length;
			if ( r.unparsed.length ) {
				process.stderr.write( 'gen-fortran-mixed-arith: ' + f + ': could not parse line(s) ' + r.unparsed.join( ', ' ) + '\n' );
			}
			if ( r.sites.length ) {
				out[ f.replace( /\.(f|f90)$/i, '' ).toLowerCase() ] = r.sites;
			}
		}
	}
	const sorted = {};
	Object.keys( out ).sort().forEach( ( k ) => {
		sorted[ k ] = out[ k ];
	});
	return { 'text': JSON.stringify( sorted, null, '\t' ) + '\n', unparsed };
}

function main( argv ) {
	if ( !fs.existsSync( REF.SRC ) ) {
		console.error( 'gen-fortran-mixed-arith: needs the Fortran sources (bin/fetch-reference.sh)' );
		process.exitCode = 2;
		return;
	}
	if ( argv[ 0 ] === '--print' ) {
		const name = argv[ 1 ].toLowerCase();
		for ( const dir of [ REF.SRC, REF.BLAS ] ) {
			for ( const ext of [ '.f', '.f90' ] ) {
				const f = path.join( dir, name + ext );
				if ( fs.existsSync( f ) ) {
					const r = analyze( f );
					for ( const s of r.sites ) {
						console.log( s.line + '\t' + s.kinds.join( ',' ) + '\t' + s.text );
					}
					if ( r.unparsed.length ) {
						console.log( 'unparsed: ' + r.unparsed.join( ', ' ) );
					}
				}
			}
		}
		return;
	}
	const { text } = generate();
	if ( argv.includes( '--check' ) ) {
		const ok = fs.existsSync( OUT ) && fs.readFileSync( OUT, 'utf8' ) === text;
		console.log( 'gen-fortran-mixed-arith: ' + ( ok ? 'data/fortran-mixed-arith.json is up to date' : 'data/fortran-mixed-arith.json is out of date; run node bin/gen-fortran-mixed-arith.mjs' ) );
		process.exitCode = ok ? 0 : 1;
		return;
	}
	fs.writeFileSync( OUT, text );
	const data = JSON.parse( text );
	const n = Object.values( data ).reduce( ( a, s ) => a + s.length, 0 );
	console.log( 'gen-fortran-mixed-arith: wrote ' + path.relative( ROOT, OUT ) + ' (' + Object.keys( data ).length + ' routines, ' + n + ' sites)' );
}

main( process.argv.slice( 2 ) );
