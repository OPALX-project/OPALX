#ifndef OPAL_OpalParser_HH
#define OPAL_OpalParser_HH

// ------------------------------------------------------------------------
// $RCSfile: OpalParser.h,v $
// ------------------------------------------------------------------------
// $Revision: 1.1.1.1 $
// ------------------------------------------------------------------------
// Copyright: see Copyright.readme
// ------------------------------------------------------------------------
//
// Class OpalParser:
//
// ------------------------------------------------------------------------
//
// $Date: 2000/03/27 09:33:43 $
// $Author: Andreas Adelmann $
//
// ------------------------------------------------------------------------

#include <memory>
#include <string>
#include <vector>
#include "OpalParser/Parser.h"

class Object;
class Token;
class Statement;

// Class OpalParser
// ------------------------------------------------------------------------
/// The default parser for OPAL-9.
//  The parser reads a command name and keyword and looks up the keyword
//  in the main directory.  If it finds an object, it makes a clone with the
//  name read and calls the parser for the cloned object.  If that parser
//  succeeds, it calls the clone's execute() function.  As required, it
//  first updates the data structure to ensure that everything is up-to-date.
//  Optionally, command execution is also traced.
//
//  Derived parsers may have their own directory, thus changing the set
//  of recognized commands.

class OpalParser : public Parser {
public:
    OpalParser();
    virtual ~OpalParser();

    /// Parse and execute current statement.
    void parse(Statement&) const override;

    /// Validate a body once in an isolated name/assignment scope. Never executes
    /// inactive includes/options, evaluates runtime expressions or changes this
    /// parser's stop state. Derived parsers preserve their command context.
    void validate(Statement&) const override;

    /// Read complete statement from a token stream.
    Statement* readStatement(TokenStream*) const override;

    /// Read current stream.
    //  Read, parse, and execute statements one at a time.
    virtual void run() const;

    /// Read given stream.
    //  Switch to given stream, then read, parse, and execute statements
    //  one at a time. Used for CALL statements and macros.
    //  Takes ownership of the given stream, including on exceptions.
    void run(TokenStream*) const override;

    /// Set stop flag.
    //  Causes [tt]run()[/tt] to return when the next statement should be
    //  read.
    void stop() const;

    /// Return next input token.
    static Token readToken();

protected:
    /// Use a fresh parser/context and an input boundary: a single-statement
    /// TRACK body must not consume tokens from the containing input stream.
    static void validateBody(Statement&, const OpalParser& checker);

    /// Execute or check the current command.
    virtual void execute(Object*, const std::string&) const;

    /// Find object by name in the main directory.
    virtual Object* find(const std::string&) const;

    /// Parse executable command.
    virtual void parseAction(Statement&) const;

    /// Parse assignment statement.
    virtual void parseAssign(Statement&) const;

    /// Parse definition.
    virtual void parseDefine(Statement&) const;

    /// Check for end of statement.
    virtual void parseEnd(Statement&) const;

    /// Parse macro definition or call.
    virtual void parseMacro(const std::string& name, Statement&) const;

    /// Print help on named command.
    virtual void printHelp(const std::string&) const;

private:
    // Not implemented.
    OpalParser(const OpalParser&);
    void operator=(const OpalParser&);

    // Parse a bracketed token list into statement.
    static void parseBracketList(char close, Statement&);

    // Parse a token list into statement.
    static void parseTokenList(Statement&);

    // get hint on cause of error
    static std::string getHint(const std::string&, const std::string& = "attribute");

    // This flag is set by all commands which return from a mode.
    mutable bool stopFlag;

    // The stack of input streams ("CALL", "MACRO", etc.).
    static std::vector<std::shared_ptr<TokenStream> > inputStack;
};

#endif  // OPAL_OpalParser_HH
