'use strict';

// Documentation-health predicates, shared by the lint rules that gate them
// (jsdoc-param-description, jsdoc-summary, jsdoc-example-esm) and by the
// documentation site's report (bin/docs/extract.js → doc-health.json). One
// definition, so the gate and the report cannot disagree.

var fs = require( 'fs' );
var path = require( 'path' );
var doctrine = require( 'doctrine' );

var ROUTINE_DOCS_PATH = path.join( __dirname, '..', '..', 'data', 'fortran-routine-docs.json' );
var routineDocs = null;

// A Fortran operand chain whose `*` a markdown pass turned into `_`
// (`A__T_x`, `alpha_A_x`, `U^T_A_Q`, `A _ X`). The head is one letter, two
// lowercase letters (`ca_A`) or a scalar's name; the parts after `_` are
// short, so names (`Q_out`, `DLASYF_RK`, `dsytrf_rk`) do not match.
var MANGLED = /(^|[^\w])((?:[A-Za-z]|[a-z]{2}|alpha|beta|lambda|scale)(?:\^[TH])?(?:(?:__?| _ )[A-Za-z]{1,2}[0-9]?)+)\b/;

// …followed by an operator: the form the description check reports.
var MANGLED_OPERATOR = new RegExp( MANGLED.source + ' ?(?:=|\\+|,|\\))' );

// Words a sentence cannot end on: a summary ending in one was cut off at a
// Fortran line wrap ("…using the.") or inside a formula ("A := alpha.").
var DANGLING = [
	'a', 'an', 'the', 'of', 'to', 'and', 'or', 'nor', 'with', 'where', 'using',
	'such', 'that', 'which', 'whose', 'for', 'by', 'in', 'on', 'from', 'as',
	'into', 'onto', 'at', 'via', 'than', 'then', 'either', 'both', 'each',
	'between', 'is', 'are', 'be', 'its', 'their', 'if', 'when', 'and/or',
	'alpha', 'beta'
];

/**
* Parses a JSDoc block comment's value (the text between `/*` and `*\/`).
*
* @param {string} value - comment value, starting with `*`
* @returns {Object} doctrine result `{ description, tags }` (tags carry `lineNumber`, 0-based within the comment)
*/
function parse( value ) {
	// doctrine silently drops EVERY tag of a comment whose @module names a
	// scoped package (`@module @scope/pkg`); strip that inner `@` first.
	var text = String( value ).replace( /(@module\s+)@/g, '$1' );
	try {
		return doctrine.parse( '/*' + text + '*/', { 'unwrap': true, 'sloppy': true, 'lineNumbers': true } );
	} catch ( err ) {
		return { 'description': '', 'tags': [] };
	}
}

function normalize( s ) {
	return String( s || '' ).replace( /[`'"*_.,:;\s-]/g, '' ).toLowerCase();
}

/**
* Returns whether a `@param` description says nothing beyond the parameter's name.
*
* @param {string} name - parameter name
* @param {string} description - description text
* @returns {boolean} boolean
*/
function isPlaceholderParam( name, description ) {
	var d = normalize( description );
	return d === '' || d === normalize( name );
}

/**
* Returns the first sentence of a description.
*
* @param {string} description - description text
* @returns {string} first sentence
*/
function firstSentence( description ) {
	var para = String( description || '' ).split( /\n\s*\n/ )[ 0 ].replace( /\s+/g, ' ' ).trim();
	var m = /^([\s\S]*?[.!?])(\s|$)/.exec( para );
	return ( m ) ? m[ 1 ] : para;
}

/**
* Returns the reference Purpose text of a routine (whitespace collapsed), or null.
*
* @param {string} routine - routine name
* @returns {(string|null)} Purpose text
*/
function purposeOf( routine ) {
	var d;
	var i;
	if ( !routineDocs ) {
		routineDocs = fs.existsSync( ROUTINE_DOCS_PATH ) ? JSON.parse( fs.readFileSync( ROUTINE_DOCS_PATH, 'utf8' ) ) : {};
	}
	d = routineDocs[ String( routine || '' ).toLowerCase() ];
	if ( !d ) {
		return null;
	}
	for ( i = 0; i < d.sections.length; i++ ) {
		if ( d.sections[ i ].title === 'Purpose' ) {
			return d.sections[ i ].lines.replace( /\s+/g, ' ' ).trim();
		}
	}
	return null;
}

/**
* Returns the words of a text, lowercased, with their end offsets.
*
* @private
* @param {string} text - text
* @returns {Array<Object>} `{ word, end }`
*/
function words( text ) {
	var out = [];
	var re = /[A-Za-z0-9]+|[ᵀᴴ]/g;
	var m = re.exec( text );
	while ( m ) {
		// `Aᵀ` is the reference's `A**T`: words a, t.
		out.push({ 'word': { 'ᵀ': 't', 'ᴴ': 'h' }[ m[ 0 ] ] || m[ 0 ].toLowerCase(), 'end': m.index + m[ 0 ].length });
		m = re.exec( text );
	}
	return out;
}

/**
* Returns the rest of the reference sentence a summary was cut from, or null.
*
* A summary is cut when it is a strict prefix of the routine's reference Purpose and the Purpose goes on, in the same sentence, into a formula ("Solves one of the systems of equations." ← "ZTRSV solves one of the systems of equations A*x = b, …"). The summary's first word (its verb) is not compared.
*
* @param {string} s - summary sentence
* @param {string} routine - routine name
* @returns {(string|null)} the rest of the reference sentence
*/
function cutFromReference( s, routine ) {
	var purpose = purposeOf( routine );
	var sw;
	var pw;
	var rest;
	var i;
	if ( !purpose ) {
		return null;
	}
	sw = words( s );
	pw = words( purpose );
	if ( pw.length && pw[ 0 ].word === String( routine ).toLowerCase() ) {
		pw = pw.slice( 1 );
	}
	if ( sw.length < 3 || sw.length >= pw.length ) {
		return null;
	}
	for ( i = 1; i < sw.length; i++ ) {
		if ( sw[ i ].word !== pw[ i ].word ) {
			return null;
		}
	}
	rest = purpose.slice( pw[ sw.length - 1 ].end ).trim();

	// The reference sentence ends here, or goes on with a clause a summary may
	// drop ("…, where A is N-by-N"): not a cut.
	if ( /^([.,;]|$)/.test( rest ) ) {
		return null;
	}
	// It goes on into a formula (`A*x = b`, `:= alpha*…`, `**T`): a cut.
	if ( /^(:=|=|\*|[A-Za-z][A-Za-z0-9]{0,2}\s*(\*|:=|=))/.test( rest ) ) {
		return rest;
	}
	return null;
}

/**
* Returns a problem with Fortran operators mangled into underscores (`A__T_x = b`, from a markdown pass over `A**T*x = b`), or null.
*
* @param {string} description - description text
* @returns {(string|null)} problem
*/
function manglingProblem( description ) {
	var text = String( description || '' );
	var spans = text.match( /`[^`]*`/g ) || [];
	var m;
	var i;
	// The comment's own line prefix `*`, turned into `_`.
	m = /(^|\n)_( .*)?(\n|$)/.exec( text );
	if ( m ) {
		return 'a description line starts with `_` where the comment\'s `*` was ("_' + ( m[ 2 ] || '' ).slice( 0, 30 ) + '")';
	}
	// Outside code spans, where `V_k` and `Q_out` are names.
	m = MANGLED_OPERATOR.exec( text.replace( /`[^`]*`/g, '``' ) );
	if ( m ) {
		return 'description has Fortran `*` mangled into `_` ("' + m[ 2 ] + '"); write the formula in Unicode (A·x, Aᵀ, Aᴴ, α)';
	}
	// Inside one, only the unambiguous `**T` → `__T` / `*_T`.
	for ( i = 0; i < spans.length; i++ ) {
		if ( /[A-Za-z)](__|\*_)[TH]\b/.test( spans[ i ] ) ) {
			return 'description has Fortran `*` mangled into `_` (' + spans[ i ] + '); write `**T` / `**H`, or the formula in Unicode';
		}
	}
	return null;
}

/**
* Returns a problem when the summary's sentence goes on after its period ("…C·Qᵀ. where Q is…", "(e.g. from TSQR)"), or null.
*
* @param {string} description - description text
* @returns {(string|null)} problem
*/
function continuationProblem( description ) {
	var para = String( description || '' ).split( /\n\s*\n/ )[ 0 ].replace( /\s+/g, ' ' ).trim();
	var s = firstSentence( para );
	var rest = para.slice( s.length ).trim();
	if ( /^([a-z]|[A-Z]+-by-[A-Z])/.test( rest ) ) {
		return 'summary ends mid-sentence ("' + s + '" … "' + rest.slice( 0, 30 ) + '"); the period splits one sentence in two';
	}
	return null;
}

/**
* Returns a problem with a summary cut off mid-statement, or null.
*
* @param {string} s - summary sentence (ends in a period)
* @param {string} [routine] - routine name, to compare with the reference Purpose
* @returns {(string|null)} problem
*/
function truncationProblem( s, routine ) {
	var last = ( /([A-Za-z/]+)\s*[.!?]$/.exec( s ) || [] )[ 1 ];
	var open = ( s.match( /[([]/g ) || [] ).length;
	var close = ( s.match( /[)\]]/g ) || [] ).length;
	var rest;
	if ( last && DANGLING.indexOf( last ) >= 0 ) {
		return 'summary is cut off: it ends on "' + last + '" ("' + s + '"); write the whole first sentence';
	}
	if ( /\bone of the [\w-]+ (operations|equations)\.$|\bthe [\w -]*(operation|update)\.$/.test( s ) ) {
		return 'summary names the operation but not its formula ("' + s + '"); write the formula into the sentence';
	}
	if ( /\b(i\.e|e\.g)\.$/.test( s ) ) {
		return 'summary is cut off at "' + s.slice( -4 ) + '" ("' + s + '"); write "that is" or "for example", or rephrase';
	}
	if ( /(\s\.|(\.\s?){3})$/.test( s ) ) {
		return 'summary is cut off at an ellipsis ("' + s + '"); write the whole first sentence';
	}
	if ( open !== close ) {
		return 'summary is cut off: its parentheses do not balance ("' + s + '"); write the whole first sentence';
	}
	if ( routine ) {
		rest = cutFromReference( s, routine );
		if ( rest ) {
			return 'summary is cut off before the reference formula ("' + s + '" … "' + rest.slice( 0, 40 ) + '"); write the whole first sentence';
		}
	}
	return null;
}

/**
* Returns a problem with a function's (or module's) summary, or null.
*
* @param {Object} doc - parsed JSDoc
* @param {string} [routine] - routine name, to compare the summary with the reference Purpose
* @returns {(string|null)} problem
*/
function summaryProblem( doc, routine ) {
	var s = firstSentence( doc.description );
	var i;
	for ( i = 0; i < doc.tags.length; i++ ) {
		if ( doc.tags[ i ].title === 'license' ) {
			return 'a function JSDoc carries an `@license` tag; the license belongs in the file header, and the description belongs here';
		}
	}
	if ( !s ) {
		return 'no description: the JSDoc must open with a one-sentence summary';
	}
	if ( /\b(TODO|FIXME|TBD)\b/.test( s ) ) {
		return 'summary is a scaffold placeholder ("' + s + '")';
	}
	if ( /:\s*\.?$/.test( s ) ) {
		return 'summary ends mid-statement ("' + s + '"); it must stand alone as a complete sentence';
	}
	if ( !/[.!?]$/.test( s ) ) {
		return 'summary must be a sentence ending in a period ("' + s + '")';
	}
	return truncationProblem( s, routine ) || continuationProblem( doc.description ) || manglingProblem( doc.description );
}

/**
* Returns a problem with an `@example` body, or null.
*
* @param {string} code - example code
* @returns {(string|null)} problem
*/
function exampleProblem( code ) {
	if ( /\brequire\s*\(/.test( code ) ) {
		return '@example uses CommonJS `require`; the package is ESM, so examples must `import`';
	}
	return null;
}

/**
* Finds the JSDoc of the function a module default-exports (`function f(…)` + `export default f;`).
*
* @param {Object} sourceCode - ESLint SourceCode
* @returns {(Object|null)} `{ comment, fn }`
*/
function exportedFunctionDoc( sourceCode ) {
	var body = sourceCode.ast.body;
	var name = null;
	var fn = null;
	var comments;
	var c;
	var i;
	for ( i = 0; i < body.length; i++ ) {
		if ( body[ i ].type === 'ExportDefaultDeclaration' && body[ i ].declaration.type === 'Identifier' ) {
			name = body[ i ].declaration.name;
		}
	}
	for ( i = 0; i < body.length && name; i++ ) {
		if ( body[ i ].type === 'FunctionDeclaration' && body[ i ].id && body[ i ].id.name === name ) {
			fn = body[ i ];
		}
	}
	if ( !fn ) {
		return null;
	}
	// The nearest JSDoc block above the function, skipping line comments
	// (`// Signature note: …`, eslint directives) in between.
	comments = sourceCode.getCommentsBefore( fn ).filter( function f( x ) {
		return x.type === 'Block';
	});
	c = comments[ comments.length - 1 ];
	if ( !c || c.type !== 'Block' || c.value.charAt( 0 ) !== '*' ) {
		return { 'comment': null, 'fn': fn };
	}
	return { 'comment': c, 'fn': fn };
}

/**
* Returns the ESLint `loc` of a 0-based line within a comment.
*
* @param {Object} comment - comment node
* @param {number} line - 0-based line within the comment
* @returns {Object} loc
*/
function lineLoc( comment, line ) {
	var l = comment.loc.start.line + ( line || 0 );
	return { 'start': { 'line': l, 'column': 0 }, 'end': { 'line': l, 'column': 80 } };
}

// Module source files whose JSDoc is the public or internal contract.
var SOURCE = /(^|\/)lib\/(blas|lapack|arpack)\/[^/]+\/lib\/[^/]+\.js$/;

module.exports = {
	'parse': parse,
	'isPlaceholderParam': isPlaceholderParam,
	'firstSentence': firstSentence,
	'summaryProblem': summaryProblem,
	'truncationProblem': truncationProblem,
	'manglingProblem': manglingProblem,
	'continuationProblem': continuationProblem,
	'cutFromReference': cutFromReference,
	'purposeOf': purposeOf,
	'MANGLED': MANGLED,
	'exampleProblem': exampleProblem,
	'exportedFunctionDoc': exportedFunctionDoc,
	'lineLoc': lineLoc,
	'SOURCE': SOURCE
};
