// Find the Fortran statements whose evaluation order a JS translation can get
// wrong (ticket 0161). gfortran evaluates `A + B + C` left to right, forms each
// complex product whole before adding it, and binds `**` tighter than `*` and
// `/`. A translation that writes `y += a + b`, splits `bR*cR - bI*cI` into a
// longer sum, or writes `a * x * x` for `A*X**2` rounds differently from the
// reference. A JS lint rule cannot see these (a misgrouped real sum and a correct
// complex product have the same shape), so the candidates are found here, in the
// Fortran, and each one is recorded as reviewed against its JS.
//
// Shapes (a statement can have more than one):
//   accumulate    X = X ± A ± B ...  (floating point; 3+ terms, the first the
//                 left-hand side itself): JS must add left to right, not
//                 `x += a + b`.
//   complex-term  a complex product (two complex factors) that is not the first
//                 term of a sum, at any nesting level: its real and imaginary
//                 parts must be formed whole before they are added.
//   power         A*X**k or A/X**k at any nesting level (`**` binds first: `A*(X*X)`),
//                 or an exponent that is not a literal (an integer variable is
//                 libgcc's repeated squaring, `util.powi`; a real one is libm pow).
//
// Integer and logical statements are skipped: their arithmetic is exact. Types
// come from the declarations; an undeclared name takes Fortran's implicit type.

const CPLX_FN = /^(DCONJG|DCMPLX|CONJG|CMPLX|ZLADIV)$/;
const REAL_FN = /^(DBLE|DIMAG|ABS|DABS|CABS1|DCABS1|SQRT|DSQRT|MAX|MIN|SIGN|DSIGN|REAL|AIMAG|DREAL|DNRM2|DZNRM2|DLAPY2|DLAPY3|DLAMCH|DDOT|LOG|EXP|INT|NINT)$/;

/**
* Splits Fortran source into statements (continuations joined, comments and blanks dropped), each with its first line number and its text upper-cased with all blanks removed.
*
* @param {string} text - Fortran source
* @param {boolean} free - free form (`.f90`) rather than fixed form (`.f`)
* @returns {Array<Object>} statements `{ line, text }`
*/
export function statements( text, free ) {
	const out = [];
	const lines = text.split( '\n' );
	for ( let i = 0; i < lines.length; i++ ) {
		let l = lines[ i ];
		if ( !free && /^[cC*!]/.test( l ) ) {
			continue;
		}
		l = l.replace( /!.*$/, '' );
		if ( l.trim() === '' ) {
			continue;
		}
		if ( !free && /^ {5}\S/.test( l ) && out.length ) {
			out[ out.length - 1 ].text += l.slice( 6 );
			continue;
		}
		if ( free && out.length && /&\s*$/.test( out[ out.length - 1 ].text ) ) {
			out[ out.length - 1 ].text = out[ out.length - 1 ].text.replace( /&\s*$/, '' ) + l.replace( /^\s*&/, '' );
			continue;
		}
		out.push( { 'line': i + 1, 'text': l } );
	}
	return out.map( ( s ) => ( { 'line': s.line, 'text': s.text.replace( /\s+/g, '' ).replace( /^\d+/, '' ).toUpperCase() } ) );
}

/**
* Splits an expression at the depth-0 occurrences of the given operator characters (unary signs and exponent signs excluded).
*
* @param {string} s - expression (no blanks)
* @param {string} ops - operator characters
* @returns {Array<Array<string>>} `[ op, operand ]` pairs; the first op is ''
*/
export function splitTop( s, ops ) {
	const parts = [];
	let depth = 0;
	let cur = '';
	let op = '';
	for ( let i = 0; i < s.length; i++ ) {
		const c = s[ i ];
		if ( c === '(' ) {
			depth += 1;
		} else if ( c === ')' ) {
			depth -= 1;
		}
		const prev = s[ i - 1 ] || '';
		const prev2 = s[ i - 2 ] || '';
		const sign = c === '+' || c === '-';
		const expSign = sign && /[ED]/.test( prev ) && /[0-9.]/.test( prev2 );
		const unary = sign && ( i === 0 || /[*/(,=^]/.test( prev ) );
		if ( depth === 0 && ops.includes( c ) && !expSign && !unary && cur !== '' ) {
			parts.push( [ op, cur ] );
			op = c;
			cur = '';
			continue;
		}
		cur += c;
	}
	parts.push( [ op, cur ] );
	return parts;
}

/**
* Reads the declared type of each name in a routine: 'integer', 'real', 'complex' or 'other'.
*
* @param {Array<Object>} stmts - statements
* @returns {Object} name to type
*/
export function declaredTypes( stmts ) {
	const types = {};
	for ( const s of stmts ) {
		if ( /FUNCTION/.test( s.text ) ) {
			continue;
		}
		const m = s.text.match( /^(INTEGER(?:\*\d)?|DOUBLEPRECISION|REAL\*8|REAL|COMPLEX\*16|DOUBLECOMPLEX|COMPLEX|LOGICAL|CHARACTER(?:\*(?:\d+|\(\*\)))?)(?:,[A-Z]+(?:\([^)]*\))?)*(?:::)?([A-Z].*)$/ );
		if ( !m ) {
			continue;
		}
		let kind = 'real';
		if ( /INTEGER/.test( m[ 1 ] ) ) {
			kind = 'integer';
		} else if ( /COMPLEX/.test( m[ 1 ] ) ) {
			kind = 'complex';
		} else if ( /LOGICAL|CHARACTER/.test( m[ 1 ] ) ) {
			kind = 'other';
		}
		for ( const [ , item ] of splitTop( m[ 2 ], ',' ) ) {
			const name = item.replace( /\(.*$/, '' ).replace( /=.*$/, '' ).replace( /\*.*$/, '' );
			if ( name ) {
				types[ name ] = kind;
			}
		}
	}
	return types;
}

function implicitType( name ) {
	return /^[I-N]/.test( name ) ? 'integer' : 'real';
}

function factorKind( x, types ) {
	const f = x.replace( /^[-+]/, '' );
	if ( /^\([-+0-9.ED]+,[-+0-9.ED]+\)$/.test( f ) ) {
		return 'complex';
	}
	const m = f.match( /^([A-Z][A-Z0-9_]*)(\(.*\))?$/ );
	if ( m ) {
		if ( CPLX_FN.test( m[ 1 ] ) ) {
			return 'complex';
		}
		if ( REAL_FN.test( m[ 1 ] ) ) {
			return 'real';
		}
		return types[ m[ 1 ] ] || implicitType( m[ 1 ] );
	}
	if ( /^\(.*\)$/.test( f ) ) {
		return exprKind( f.slice( 1, -1 ), types );
	}
	return 'real';
}

function exprKind( e, types ) {
	for ( const [ , term ] of splitTop( e, '+-' ) ) {
		for ( const [ , f ] of splitTop( term.replace( /\*\*/g, '^' ), '*/' ) ) {
			if ( factorKind( splitTop( f, '^' )[ 0 ][ 1 ], types ) === 'complex' ) {
				return 'complex';
			}
		}
	}
	return 'real';
}

// The expression and every parenthesized sub-expression or argument in it.
function groups( e ) {
	const out = [ e ];
	const open = [];
	for ( let i = 0; i < e.length; i++ ) {
		if ( e[ i ] === '(' ) {
			open.push( i );
		} else if ( e[ i ] === ')' ) {
			const a = open.pop();
			for ( const [ , arg ] of splitTop( e.slice( a + 1, i ), ',' ) ) {
				out.push( arg );
			}
		}
	}
	return out;
}

/**
* Classifies one statement.
*
* @param {string} text - statement text (from `statements`)
* @param {Object} types - declared types
* @returns {Array<string>} the shapes it has (empty if none)
*/
export function shapesOf( text, types ) {
	const t = text.replace( /^(ELSE)?IF\(.*?\)(?=[A-Z][A-Z0-9_]*(\([^=]*\))?=[^=])/, '' );
	const m = t.match( /^([A-Z][A-Z0-9_]*)((?:\([^=]*\))?)=(?!=)(.*)$/ );
	if ( !m || /^(DO\d*[A-Z]|PARAMETER|DATA)/.test( t ) ) {
		return [];
	}
	const [ , name, idx, rhs ] = m;
	const kind = types[ name ] || implicitType( name );
	if ( kind === 'integer' || kind === 'other' ) {
		return [];
	}
	const shapes = [];
	const terms = splitTop( rhs, '+-' );
	if ( terms.length >= 3 && terms[ 0 ][ 1 ] === name + idx ) {
		shapes.push( 'accumulate' );
	}
	const pow = rhs.replace( /\*\*/g, '^' );
	const complexProduct = ( x ) => splitTop( x.replace( /\*\*/g, '^' ), '*/' ).filter( ( [ , y ] ) => factorKind( splitTop( y, '^' )[ 0 ][ 1 ], types ) === 'complex' ).length >= 2;
	if ( groups( rhs ).some( ( g ) => exprKind( g, types ) === 'complex' && splitTop( g, '+-' ).slice( 1 ).some( ( [ , x ] ) => complexProduct( x ) ) ) ) {
		shapes.push( 'complex-term' );
	}
	if ( groups( pow ).some( ( g ) => /\^\(?[A-Z]/.test( g ) || splitTop( g, '+-' ).some( ( [ , x ] ) => splitTop( x, '*/' ).slice( 1 ).some( ( [ , y ] ) => splitTop( y, '^' ).length > 1 ) ) ) ) {
		shapes.push( 'power' );
	}
	return shapes;
}

/**
* Lists the candidate statements of one Fortran source.
*
* @param {string} text - Fortran source
* @param {boolean} free - free form (`.f90`) rather than fixed form (`.f`)
* @returns {Array<Object>} `{ line, stmt, shapes }`
*/
export function candidates( text, free ) {
	const stmts = statements( text, free );
	const types = declaredTypes( stmts );
	const out = [];
	for ( const s of stmts ) {
		const shapes = shapesOf( s.text, types );
		if ( shapes.length ) {
			out.push( { 'line': s.line, 'stmt': s.text.replace( /^(ELSE)?IF\(.*?\)(?=[A-Z][A-Z0-9_]*(\([^=]*\))?=[^=])/, '' ), 'shapes': shapes } );
		}
	}
	return out;
}
