'use strict';

// Disallow allocating a Complex128 or a small Complex128Array on every call of
// a base.js function (CONVENTIONS X11, ticket 0170).
//
// `new Complex128( re, im )` to pass a scalar, or `new Complex128Array( 1 )`
// as one-element scratch, is a heap allocation on every call, often inside a
// loop. Use a module-level object instead and set it before the call:
//
//     const SCALAR = { 're': 0.0, 'im': 0.0 };   // module level
//     SCALAR.re = tauR; SCALAR.im = -tauI;
//     zscal( N, SCALAR, x, 1, 0 );
//
// or a module-level Complex128Array zeroed where it used to be allocated.
// This is safe because every routine taking a Complex128 only reads its
// parts, and the module import graph has no cycles
// (`node bin/check-complex-scalars.mjs`).
//
// Allowed: a `new Complex128` that is returned (a public result the caller
// keeps) or passed to a function parameter (a caller's callback, which may
// keep it), and anything at module level.

var path = require( 'path' );


// FUNCTIONS //

function inFunction( ancestors ) {
	return ancestors.some( function some( a ) {
		return /Function/.test( a.type );
	});
}

function enclosingFunction( ancestors ) {
	var i;
	for ( i = ancestors.length - 1; i >= 0; i-- ) {
		if ( /Function/.test( ancestors[ i ].type ) ) {
			return ancestors[ i ];
		}
	}
	return null;
}

function isParam( fn, name ) {
	return fn.params.some( function some( p ) {
		return p.type === 'Identifier' && p.name === name;
	});
}

function isSmall( arg ) {
	if ( !arg ) {
		return false;
	}
	if ( arg.type === 'ArrayExpression' ) {
		return arg.elements.length <= 8;
	}
	return arg.type === 'Literal' && typeof arg.value === 'number' && arg.value <= 4;
}


// RULE //

var rule = {
	'meta': {
		'docs': {
			'description': 'disallow a per-call Complex128 or small Complex128Array allocation in base.js'
		},
		'messages': {
			'scalar': 'per-call `new Complex128`: set the parts of a module-level { re, im } object instead (X11, ticket 0170)',
			'scratch': 'per-call small `new Complex128Array`: use module-level scratch, zeroed here if the code relies on zeros (X11, ticket 0170)'
		},
		'schema': [],
		'type': 'problem'
	},
	'create': function main( context ) {
		var src = context.sourceCode || context.getSourceCode();
		var fn = context.filename || ( context.getFilename && context.getFilename() ) || '';
		if ( path.basename( fn ) !== 'base.js' ) {
			return {};
		}
		return {
			'NewExpression': function check( node ) {
				var ancestors = src.getAncestors ? src.getAncestors( node ) : context.getAncestors();
				var parent = node.parent;
				var f;
				if ( node.callee.type !== 'Identifier' || !inFunction( ancestors ) ) {
					return;
				}
				if ( node.callee.name === 'Complex128' ) {
					if ( parent.type === 'ReturnStatement' ) {
						return;
					}
					f = enclosingFunction( ancestors );
					if ( parent.type === 'CallExpression' && parent.arguments.indexOf( node ) >= 0 && parent.callee.type === 'Identifier' && isParam( f, parent.callee.name ) ) {
						return;
					}
					context.report({ 'node': node, 'messageId': 'scalar' });
				} else if ( node.callee.name === 'Complex128Array' && isSmall( node.arguments[ 0 ] ) ) {
					context.report({ 'node': node, 'messageId': 'scratch' });
				}
			}
		};
	}
};


// EXPORTS //

module.exports = rule;
