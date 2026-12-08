'use strict';

// The exported function's JSDoc (and lib/index.js's module JSDoc, when it has
// one) opens with a complete one-sentence summary. See README.md.

var H = require( '../../lib/doc-health.cjs' );
var path = require( 'path' );
var moduleOf = require( '../../lib/module-path.cjs' ).moduleOf;

module.exports = {
	'meta': {
		'type': 'suggestion',
		'docs': { 'description': 'require a complete one-sentence summary on exported functions and modules' },
		'schema': [],
		'messages': {
			'summary': '{{problem}}'
		}
	},
	'create': function create( context ) {
		var filename = ( context.filename || ( context.getFilename && context.getFilename() ) || '' ).replace( /\\/g, '/' );
		var sourceCode = context.sourceCode || context.getSourceCode();
		if ( !H.SOURCE.test( filename ) ) {
			return {};
		}
		var mod = moduleOf( filename.split( '/' ).join( path.sep ) );
		var routine = ( mod ) ? mod.routine : null;
		function check( comment, node ) {
			var problem = H.summaryProblem( H.parse( comment.value ), routine );
			if ( problem ) {
				context.report({ 'loc': comment ? H.lineLoc( comment, 0 ) : node.loc, 'messageId': 'summary', 'data': { 'problem': problem } });
			}
		}
		return {
			'Program:exit': function onExit() {
				var found;
				var first;
				var mod;
				if ( /\/lib\/index\.js$/.test( filename ) ) {
					// Module JSDoc is optional; when present it is the routine's
					// summary. It sits above the first statement, so a later
					// inline type cast (`/** @type {…} */ ( fn )`) is not it.
					first = ( sourceCode.ast.body.length ) ? sourceCode.ast.body[ 0 ].range[ 0 ] : Infinity;
					mod = sourceCode.getAllComments().filter( function f( c ) {
						return c.type === 'Block' && c.value.charAt( 0 ) === '*' && !/@license/.test( c.value ) && c.range[ 1 ] <= first;
					})[ 0 ];
					if ( mod ) {
						check( mod, sourceCode.ast );
					}
					return;
				}
				found = H.exportedFunctionDoc( sourceCode );
				if ( !found ) {
					return;
				}
				if ( !found.comment ) {
					context.report({ 'node': found.fn, 'messageId': 'summary', 'data': { 'problem': 'exported function has no JSDoc' } });
					return;
				}
				check( found.comment, found.fn );
			}
		};
	}
};
