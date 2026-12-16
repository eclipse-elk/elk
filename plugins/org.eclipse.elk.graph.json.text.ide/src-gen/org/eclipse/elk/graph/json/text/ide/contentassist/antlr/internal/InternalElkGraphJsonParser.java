package org.eclipse.elk.graph.json.text.ide.contentassist.antlr.internal;

import java.io.InputStream;
import org.eclipse.xtext.*;
import org.eclipse.xtext.parser.*;
import org.eclipse.xtext.parser.impl.*;
import org.eclipse.emf.ecore.util.EcoreUtil;
import org.eclipse.emf.ecore.EObject;
import org.eclipse.xtext.parser.antlr.XtextTokenStream;
import org.eclipse.xtext.parser.antlr.XtextTokenStream.HiddenTokens;
import org.eclipse.xtext.ide.editor.contentassist.antlr.internal.AbstractInternalContentAssistParser;
import org.eclipse.xtext.ide.editor.contentassist.antlr.internal.DFA;
import org.eclipse.elk.graph.json.text.services.ElkGraphJsonGrammarAccess;



import org.antlr.runtime.*;
import java.util.Stack;
import java.util.List;
import java.util.ArrayList;

/*******************************************************************************
 * Copyright (c) 2020 Kiel University and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.
 *
 * This Source Code may also be made available under the following Secondary
 * Licenses when the conditions for such availability set forth in the Eclipse
 * Public License v. 2.0 are satisfied: GPL-3.0 which is available at
 * https://www.gnu.org/licenses/gpl-3.0-standalone.html.
 *
 * SPDX-License-Identifier: EPL-2.0 OR GPL-3.0-or-later
 *******************************************************************************/
@SuppressWarnings("all")
public class InternalElkGraphJsonParser extends AbstractInternalContentAssistParser {
    public static final String[] tokenNames = new String[] {
        "<invalid>", "<EOR>", "<DOWN>", "<UP>", "RULE_STRING", "RULE_ID", "RULE_SIGNED_INT", "RULE_FLOAT", "RULE_INT", "RULE_ML_COMMENT", "RULE_SL_COMMENT", "RULE_WS", "RULE_ANY_OTHER", "'true'", "'false'", "'null'", "'\"children\"'", "'\\'children\\''", "'children'", "'\"ports\"'", "'\\'ports\\''", "'ports'", "'\"labels\"'", "'\\'labels\\''", "'labels'", "'\"edges\"'", "'\\'edges\\''", "'edges'", "'\"layoutOptions\"'", "'\\'layoutOptions\\''", "'layoutOptions'", "'\"properties\"'", "'\\'properties\\''", "'properties'", "'\"id\"'", "'\\'id\\''", "'id'", "'\"x\"'", "'\\'x\\''", "'x'", "'\"y\"'", "'\\'y\\''", "'y'", "'\"width\"'", "'\\'width\\''", "'width'", "'\"height\"'", "'\\'height\\''", "'height'", "'\"sources\"'", "'\\'sources\\''", "'sources'", "'\"targets\"'", "'\\'targets\\''", "'targets'", "'\"text\"'", "'\\'text\\''", "'text'", "'{'", "','", "'}'", "':'", "'['", "']'"
    };
    public static final int T__50=50;
    public static final int T__19=19;
    public static final int T__15=15;
    public static final int T__59=59;
    public static final int T__16=16;
    public static final int T__17=17;
    public static final int T__18=18;
    public static final int T__55=55;
    public static final int T__56=56;
    public static final int T__13=13;
    public static final int T__57=57;
    public static final int T__14=14;
    public static final int T__58=58;
    public static final int T__51=51;
    public static final int T__52=52;
    public static final int T__53=53;
    public static final int T__54=54;
    public static final int T__60=60;
    public static final int T__61=61;
    public static final int RULE_ID=5;
    public static final int T__26=26;
    public static final int T__27=27;
    public static final int T__28=28;
    public static final int RULE_INT=8;
    public static final int T__29=29;
    public static final int T__22=22;
    public static final int RULE_ML_COMMENT=9;
    public static final int T__23=23;
    public static final int T__24=24;
    public static final int T__25=25;
    public static final int T__62=62;
    public static final int T__63=63;
    public static final int T__20=20;
    public static final int T__21=21;
    public static final int RULE_STRING=4;
    public static final int RULE_SL_COMMENT=10;
    public static final int T__37=37;
    public static final int T__38=38;
    public static final int T__39=39;
    public static final int T__33=33;
    public static final int T__34=34;
    public static final int T__35=35;
    public static final int T__36=36;
    public static final int EOF=-1;
    public static final int T__30=30;
    public static final int T__31=31;
    public static final int T__32=32;
    public static final int RULE_WS=11;
    public static final int RULE_SIGNED_INT=6;
    public static final int RULE_ANY_OTHER=12;
    public static final int T__48=48;
    public static final int T__49=49;
    public static final int T__44=44;
    public static final int T__45=45;
    public static final int RULE_FLOAT=7;
    public static final int T__46=46;
    public static final int T__47=47;
    public static final int T__40=40;
    public static final int T__41=41;
    public static final int T__42=42;
    public static final int T__43=43;

    // delegates
    // delegators


        public InternalElkGraphJsonParser(TokenStream input) {
            this(input, new RecognizerSharedState());
        }
        public InternalElkGraphJsonParser(TokenStream input, RecognizerSharedState state) {
            super(input, state);
             
        }
        

    public String[] getTokenNames() { return InternalElkGraphJsonParser.tokenNames; }
    public String getGrammarFileName() { return "InternalElkGraphJson.g"; }


    	private ElkGraphJsonGrammarAccess grammarAccess;

    	public void setGrammarAccess(ElkGraphJsonGrammarAccess grammarAccess) {
    		this.grammarAccess = grammarAccess;
    	}

    	@Override
    	protected Grammar getGrammar() {
    		return grammarAccess.getGrammar();
    	}

    	@Override
    	protected String getValueForTokenName(String tokenName) {
    		return tokenName;
    	}



    // $ANTLR start "entryRuleElkNode"
    // InternalElkGraphJson.g:64:1: entryRuleElkNode : ruleElkNode EOF ;
    public final void entryRuleElkNode() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:65:1: ( ruleElkNode EOF )
            // InternalElkGraphJson.g:66:1: ruleElkNode EOF
            {
             before(grammarAccess.getElkNodeRule()); 
            pushFollow(FOLLOW_1);
            ruleElkNode();

            state._fsp--;

             after(grammarAccess.getElkNodeRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleElkNode"


    // $ANTLR start "ruleElkNode"
    // InternalElkGraphJson.g:73:1: ruleElkNode : ( ( rule__ElkNode__Group__0 ) ) ;
    public final void ruleElkNode() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:77:2: ( ( ( rule__ElkNode__Group__0 ) ) )
            // InternalElkGraphJson.g:78:2: ( ( rule__ElkNode__Group__0 ) )
            {
            // InternalElkGraphJson.g:78:2: ( ( rule__ElkNode__Group__0 ) )
            // InternalElkGraphJson.g:79:3: ( rule__ElkNode__Group__0 )
            {
             before(grammarAccess.getElkNodeAccess().getGroup()); 
            // InternalElkGraphJson.g:80:3: ( rule__ElkNode__Group__0 )
            // InternalElkGraphJson.g:80:4: rule__ElkNode__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkNode__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkNodeAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkNode"


    // $ANTLR start "ruleNodeElement"
    // InternalElkGraphJson.g:90:1: ruleNodeElement : ( ( rule__NodeElement__Alternatives ) ) ;
    public final void ruleNodeElement() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:94:2: ( ( ( rule__NodeElement__Alternatives ) ) )
            // InternalElkGraphJson.g:95:2: ( ( rule__NodeElement__Alternatives ) )
            {
            // InternalElkGraphJson.g:95:2: ( ( rule__NodeElement__Alternatives ) )
            // InternalElkGraphJson.g:96:3: ( rule__NodeElement__Alternatives )
            {
             before(grammarAccess.getNodeElementAccess().getAlternatives()); 
            // InternalElkGraphJson.g:97:3: ( rule__NodeElement__Alternatives )
            // InternalElkGraphJson.g:97:4: rule__NodeElement__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__NodeElement__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getNodeElementAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleNodeElement"


    // $ANTLR start "entryRuleElkPort"
    // InternalElkGraphJson.g:106:1: entryRuleElkPort : ruleElkPort EOF ;
    public final void entryRuleElkPort() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:107:1: ( ruleElkPort EOF )
            // InternalElkGraphJson.g:108:1: ruleElkPort EOF
            {
             before(grammarAccess.getElkPortRule()); 
            pushFollow(FOLLOW_1);
            ruleElkPort();

            state._fsp--;

             after(grammarAccess.getElkPortRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleElkPort"


    // $ANTLR start "ruleElkPort"
    // InternalElkGraphJson.g:115:1: ruleElkPort : ( ( rule__ElkPort__Group__0 ) ) ;
    public final void ruleElkPort() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:119:2: ( ( ( rule__ElkPort__Group__0 ) ) )
            // InternalElkGraphJson.g:120:2: ( ( rule__ElkPort__Group__0 ) )
            {
            // InternalElkGraphJson.g:120:2: ( ( rule__ElkPort__Group__0 ) )
            // InternalElkGraphJson.g:121:3: ( rule__ElkPort__Group__0 )
            {
             before(grammarAccess.getElkPortAccess().getGroup()); 
            // InternalElkGraphJson.g:122:3: ( rule__ElkPort__Group__0 )
            // InternalElkGraphJson.g:122:4: rule__ElkPort__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkPort__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkPortAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkPort"


    // $ANTLR start "rulePortElement"
    // InternalElkGraphJson.g:132:1: rulePortElement : ( ( rule__PortElement__Alternatives ) ) ;
    public final void rulePortElement() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:136:2: ( ( ( rule__PortElement__Alternatives ) ) )
            // InternalElkGraphJson.g:137:2: ( ( rule__PortElement__Alternatives ) )
            {
            // InternalElkGraphJson.g:137:2: ( ( rule__PortElement__Alternatives ) )
            // InternalElkGraphJson.g:138:3: ( rule__PortElement__Alternatives )
            {
             before(grammarAccess.getPortElementAccess().getAlternatives()); 
            // InternalElkGraphJson.g:139:3: ( rule__PortElement__Alternatives )
            // InternalElkGraphJson.g:139:4: rule__PortElement__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__PortElement__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getPortElementAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rulePortElement"


    // $ANTLR start "entryRuleElkLabel"
    // InternalElkGraphJson.g:148:1: entryRuleElkLabel : ruleElkLabel EOF ;
    public final void entryRuleElkLabel() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:149:1: ( ruleElkLabel EOF )
            // InternalElkGraphJson.g:150:1: ruleElkLabel EOF
            {
             before(grammarAccess.getElkLabelRule()); 
            pushFollow(FOLLOW_1);
            ruleElkLabel();

            state._fsp--;

             after(grammarAccess.getElkLabelRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleElkLabel"


    // $ANTLR start "ruleElkLabel"
    // InternalElkGraphJson.g:157:1: ruleElkLabel : ( ( rule__ElkLabel__Group__0 ) ) ;
    public final void ruleElkLabel() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:161:2: ( ( ( rule__ElkLabel__Group__0 ) ) )
            // InternalElkGraphJson.g:162:2: ( ( rule__ElkLabel__Group__0 ) )
            {
            // InternalElkGraphJson.g:162:2: ( ( rule__ElkLabel__Group__0 ) )
            // InternalElkGraphJson.g:163:3: ( rule__ElkLabel__Group__0 )
            {
             before(grammarAccess.getElkLabelAccess().getGroup()); 
            // InternalElkGraphJson.g:164:3: ( rule__ElkLabel__Group__0 )
            // InternalElkGraphJson.g:164:4: rule__ElkLabel__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkLabel__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkLabelAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkLabel"


    // $ANTLR start "ruleLabelElement"
    // InternalElkGraphJson.g:174:1: ruleLabelElement : ( ( rule__LabelElement__Alternatives ) ) ;
    public final void ruleLabelElement() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:178:2: ( ( ( rule__LabelElement__Alternatives ) ) )
            // InternalElkGraphJson.g:179:2: ( ( rule__LabelElement__Alternatives ) )
            {
            // InternalElkGraphJson.g:179:2: ( ( rule__LabelElement__Alternatives ) )
            // InternalElkGraphJson.g:180:3: ( rule__LabelElement__Alternatives )
            {
             before(grammarAccess.getLabelElementAccess().getAlternatives()); 
            // InternalElkGraphJson.g:181:3: ( rule__LabelElement__Alternatives )
            // InternalElkGraphJson.g:181:4: rule__LabelElement__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__LabelElement__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getLabelElementAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleLabelElement"


    // $ANTLR start "entryRuleElkEdge"
    // InternalElkGraphJson.g:190:1: entryRuleElkEdge : ruleElkEdge EOF ;
    public final void entryRuleElkEdge() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:191:1: ( ruleElkEdge EOF )
            // InternalElkGraphJson.g:192:1: ruleElkEdge EOF
            {
             before(grammarAccess.getElkEdgeRule()); 
            pushFollow(FOLLOW_1);
            ruleElkEdge();

            state._fsp--;

             after(grammarAccess.getElkEdgeRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleElkEdge"


    // $ANTLR start "ruleElkEdge"
    // InternalElkGraphJson.g:199:1: ruleElkEdge : ( ( rule__ElkEdge__Group__0 ) ) ;
    public final void ruleElkEdge() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:203:2: ( ( ( rule__ElkEdge__Group__0 ) ) )
            // InternalElkGraphJson.g:204:2: ( ( rule__ElkEdge__Group__0 ) )
            {
            // InternalElkGraphJson.g:204:2: ( ( rule__ElkEdge__Group__0 ) )
            // InternalElkGraphJson.g:205:3: ( rule__ElkEdge__Group__0 )
            {
             before(grammarAccess.getElkEdgeAccess().getGroup()); 
            // InternalElkGraphJson.g:206:3: ( rule__ElkEdge__Group__0 )
            // InternalElkGraphJson.g:206:4: rule__ElkEdge__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdge__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkEdgeAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkEdge"


    // $ANTLR start "ruleEdgeElement"
    // InternalElkGraphJson.g:216:1: ruleEdgeElement : ( ( rule__EdgeElement__Alternatives ) ) ;
    public final void ruleEdgeElement() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:220:2: ( ( ( rule__EdgeElement__Alternatives ) ) )
            // InternalElkGraphJson.g:221:2: ( ( rule__EdgeElement__Alternatives ) )
            {
            // InternalElkGraphJson.g:221:2: ( ( rule__EdgeElement__Alternatives ) )
            // InternalElkGraphJson.g:222:3: ( rule__EdgeElement__Alternatives )
            {
             before(grammarAccess.getEdgeElementAccess().getAlternatives()); 
            // InternalElkGraphJson.g:223:3: ( rule__EdgeElement__Alternatives )
            // InternalElkGraphJson.g:223:4: rule__EdgeElement__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__EdgeElement__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getEdgeElementAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleEdgeElement"


    // $ANTLR start "ruleElkEdgeSources"
    // InternalElkGraphJson.g:233:1: ruleElkEdgeSources : ( ( rule__ElkEdgeSources__Group__0 ) ) ;
    public final void ruleElkEdgeSources() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:237:2: ( ( ( rule__ElkEdgeSources__Group__0 ) ) )
            // InternalElkGraphJson.g:238:2: ( ( rule__ElkEdgeSources__Group__0 ) )
            {
            // InternalElkGraphJson.g:238:2: ( ( rule__ElkEdgeSources__Group__0 ) )
            // InternalElkGraphJson.g:239:3: ( rule__ElkEdgeSources__Group__0 )
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getGroup()); 
            // InternalElkGraphJson.g:240:3: ( rule__ElkEdgeSources__Group__0 )
            // InternalElkGraphJson.g:240:4: rule__ElkEdgeSources__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeSources__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkEdgeSourcesAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkEdgeSources"


    // $ANTLR start "ruleElkEdgeTargets"
    // InternalElkGraphJson.g:250:1: ruleElkEdgeTargets : ( ( rule__ElkEdgeTargets__Group__0 ) ) ;
    public final void ruleElkEdgeTargets() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:254:2: ( ( ( rule__ElkEdgeTargets__Group__0 ) ) )
            // InternalElkGraphJson.g:255:2: ( ( rule__ElkEdgeTargets__Group__0 ) )
            {
            // InternalElkGraphJson.g:255:2: ( ( rule__ElkEdgeTargets__Group__0 ) )
            // InternalElkGraphJson.g:256:3: ( rule__ElkEdgeTargets__Group__0 )
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getGroup()); 
            // InternalElkGraphJson.g:257:3: ( rule__ElkEdgeTargets__Group__0 )
            // InternalElkGraphJson.g:257:4: rule__ElkEdgeTargets__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeTargets__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkEdgeTargetsAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkEdgeTargets"


    // $ANTLR start "ruleElkId"
    // InternalElkGraphJson.g:267:1: ruleElkId : ( ( rule__ElkId__Group__0 ) ) ;
    public final void ruleElkId() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:271:2: ( ( ( rule__ElkId__Group__0 ) ) )
            // InternalElkGraphJson.g:272:2: ( ( rule__ElkId__Group__0 ) )
            {
            // InternalElkGraphJson.g:272:2: ( ( rule__ElkId__Group__0 ) )
            // InternalElkGraphJson.g:273:3: ( rule__ElkId__Group__0 )
            {
             before(grammarAccess.getElkIdAccess().getGroup()); 
            // InternalElkGraphJson.g:274:3: ( rule__ElkId__Group__0 )
            // InternalElkGraphJson.g:274:4: rule__ElkId__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkId__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkIdAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkId"


    // $ANTLR start "ruleElkNodeChildren"
    // InternalElkGraphJson.g:284:1: ruleElkNodeChildren : ( ( rule__ElkNodeChildren__Group__0 ) ) ;
    public final void ruleElkNodeChildren() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:288:2: ( ( ( rule__ElkNodeChildren__Group__0 ) ) )
            // InternalElkGraphJson.g:289:2: ( ( rule__ElkNodeChildren__Group__0 ) )
            {
            // InternalElkGraphJson.g:289:2: ( ( rule__ElkNodeChildren__Group__0 ) )
            // InternalElkGraphJson.g:290:3: ( rule__ElkNodeChildren__Group__0 )
            {
             before(grammarAccess.getElkNodeChildrenAccess().getGroup()); 
            // InternalElkGraphJson.g:291:3: ( rule__ElkNodeChildren__Group__0 )
            // InternalElkGraphJson.g:291:4: rule__ElkNodeChildren__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeChildren__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkNodeChildrenAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkNodeChildren"


    // $ANTLR start "ruleElkNodePorts"
    // InternalElkGraphJson.g:301:1: ruleElkNodePorts : ( ( rule__ElkNodePorts__Group__0 ) ) ;
    public final void ruleElkNodePorts() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:305:2: ( ( ( rule__ElkNodePorts__Group__0 ) ) )
            // InternalElkGraphJson.g:306:2: ( ( rule__ElkNodePorts__Group__0 ) )
            {
            // InternalElkGraphJson.g:306:2: ( ( rule__ElkNodePorts__Group__0 ) )
            // InternalElkGraphJson.g:307:3: ( rule__ElkNodePorts__Group__0 )
            {
             before(grammarAccess.getElkNodePortsAccess().getGroup()); 
            // InternalElkGraphJson.g:308:3: ( rule__ElkNodePorts__Group__0 )
            // InternalElkGraphJson.g:308:4: rule__ElkNodePorts__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodePorts__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkNodePortsAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkNodePorts"


    // $ANTLR start "ruleElkNodeEdges"
    // InternalElkGraphJson.g:318:1: ruleElkNodeEdges : ( ( rule__ElkNodeEdges__Group__0 ) ) ;
    public final void ruleElkNodeEdges() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:322:2: ( ( ( rule__ElkNodeEdges__Group__0 ) ) )
            // InternalElkGraphJson.g:323:2: ( ( rule__ElkNodeEdges__Group__0 ) )
            {
            // InternalElkGraphJson.g:323:2: ( ( rule__ElkNodeEdges__Group__0 ) )
            // InternalElkGraphJson.g:324:3: ( rule__ElkNodeEdges__Group__0 )
            {
             before(grammarAccess.getElkNodeEdgesAccess().getGroup()); 
            // InternalElkGraphJson.g:325:3: ( rule__ElkNodeEdges__Group__0 )
            // InternalElkGraphJson.g:325:4: rule__ElkNodeEdges__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeEdges__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkNodeEdgesAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkNodeEdges"


    // $ANTLR start "ruleElkGraphElementLabels"
    // InternalElkGraphJson.g:335:1: ruleElkGraphElementLabels : ( ( rule__ElkGraphElementLabels__Group__0 ) ) ;
    public final void ruleElkGraphElementLabels() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:339:2: ( ( ( rule__ElkGraphElementLabels__Group__0 ) ) )
            // InternalElkGraphJson.g:340:2: ( ( rule__ElkGraphElementLabels__Group__0 ) )
            {
            // InternalElkGraphJson.g:340:2: ( ( rule__ElkGraphElementLabels__Group__0 ) )
            // InternalElkGraphJson.g:341:3: ( rule__ElkGraphElementLabels__Group__0 )
            {
             before(grammarAccess.getElkGraphElementLabelsAccess().getGroup()); 
            // InternalElkGraphJson.g:342:3: ( rule__ElkGraphElementLabels__Group__0 )
            // InternalElkGraphJson.g:342:4: rule__ElkGraphElementLabels__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementLabels__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkGraphElementLabelsAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkGraphElementLabels"


    // $ANTLR start "ruleElkGraphElementProperties"
    // InternalElkGraphJson.g:352:1: ruleElkGraphElementProperties : ( ( rule__ElkGraphElementProperties__Group__0 ) ) ;
    public final void ruleElkGraphElementProperties() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:356:2: ( ( ( rule__ElkGraphElementProperties__Group__0 ) ) )
            // InternalElkGraphJson.g:357:2: ( ( rule__ElkGraphElementProperties__Group__0 ) )
            {
            // InternalElkGraphJson.g:357:2: ( ( rule__ElkGraphElementProperties__Group__0 ) )
            // InternalElkGraphJson.g:358:3: ( rule__ElkGraphElementProperties__Group__0 )
            {
             before(grammarAccess.getElkGraphElementPropertiesAccess().getGroup()); 
            // InternalElkGraphJson.g:359:3: ( rule__ElkGraphElementProperties__Group__0 )
            // InternalElkGraphJson.g:359:4: rule__ElkGraphElementProperties__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementProperties__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getElkGraphElementPropertiesAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleElkGraphElementProperties"


    // $ANTLR start "ruleShapeElement"
    // InternalElkGraphJson.g:369:1: ruleShapeElement : ( ( rule__ShapeElement__Alternatives ) ) ;
    public final void ruleShapeElement() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:373:2: ( ( ( rule__ShapeElement__Alternatives ) ) )
            // InternalElkGraphJson.g:374:2: ( ( rule__ShapeElement__Alternatives ) )
            {
            // InternalElkGraphJson.g:374:2: ( ( rule__ShapeElement__Alternatives ) )
            // InternalElkGraphJson.g:375:3: ( rule__ShapeElement__Alternatives )
            {
             before(grammarAccess.getShapeElementAccess().getAlternatives()); 
            // InternalElkGraphJson.g:376:3: ( rule__ShapeElement__Alternatives )
            // InternalElkGraphJson.g:376:4: rule__ShapeElement__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__ShapeElement__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getShapeElementAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleShapeElement"


    // $ANTLR start "entryRuleProperty"
    // InternalElkGraphJson.g:385:1: entryRuleProperty : ruleProperty EOF ;
    public final void entryRuleProperty() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:386:1: ( ruleProperty EOF )
            // InternalElkGraphJson.g:387:1: ruleProperty EOF
            {
             before(grammarAccess.getPropertyRule()); 
            pushFollow(FOLLOW_1);
            ruleProperty();

            state._fsp--;

             after(grammarAccess.getPropertyRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleProperty"


    // $ANTLR start "ruleProperty"
    // InternalElkGraphJson.g:394:1: ruleProperty : ( ( rule__Property__Group__0 ) ) ;
    public final void ruleProperty() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:398:2: ( ( ( rule__Property__Group__0 ) ) )
            // InternalElkGraphJson.g:399:2: ( ( rule__Property__Group__0 ) )
            {
            // InternalElkGraphJson.g:399:2: ( ( rule__Property__Group__0 ) )
            // InternalElkGraphJson.g:400:3: ( rule__Property__Group__0 )
            {
             before(grammarAccess.getPropertyAccess().getGroup()); 
            // InternalElkGraphJson.g:401:3: ( rule__Property__Group__0 )
            // InternalElkGraphJson.g:401:4: rule__Property__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__Property__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getPropertyAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleProperty"


    // $ANTLR start "entryRulePropertyKey"
    // InternalElkGraphJson.g:410:1: entryRulePropertyKey : rulePropertyKey EOF ;
    public final void entryRulePropertyKey() throws RecognitionException {
         
        	HiddenTokens myHiddenTokenState = ((XtextTokenStream)input).setHiddenTokens();

        try {
            // InternalElkGraphJson.g:414:1: ( rulePropertyKey EOF )
            // InternalElkGraphJson.g:415:1: rulePropertyKey EOF
            {
             before(grammarAccess.getPropertyKeyRule()); 
            pushFollow(FOLLOW_1);
            rulePropertyKey();

            state._fsp--;

             after(grammarAccess.getPropertyKeyRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	myHiddenTokenState.restore();

        }
        return ;
    }
    // $ANTLR end "entryRulePropertyKey"


    // $ANTLR start "rulePropertyKey"
    // InternalElkGraphJson.g:425:1: rulePropertyKey : ( ( rule__PropertyKey__Alternatives ) ) ;
    public final void rulePropertyKey() throws RecognitionException {

        		HiddenTokens myHiddenTokenState = ((XtextTokenStream)input).setHiddenTokens();
        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:430:2: ( ( ( rule__PropertyKey__Alternatives ) ) )
            // InternalElkGraphJson.g:431:2: ( ( rule__PropertyKey__Alternatives ) )
            {
            // InternalElkGraphJson.g:431:2: ( ( rule__PropertyKey__Alternatives ) )
            // InternalElkGraphJson.g:432:3: ( rule__PropertyKey__Alternatives )
            {
             before(grammarAccess.getPropertyKeyAccess().getAlternatives()); 
            // InternalElkGraphJson.g:433:3: ( rule__PropertyKey__Alternatives )
            // InternalElkGraphJson.g:433:4: rule__PropertyKey__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__PropertyKey__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getPropertyKeyAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);
            	myHiddenTokenState.restore();

        }
        return ;
    }
    // $ANTLR end "rulePropertyKey"


    // $ANTLR start "entryRuleStringValue"
    // InternalElkGraphJson.g:443:1: entryRuleStringValue : ruleStringValue EOF ;
    public final void entryRuleStringValue() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:444:1: ( ruleStringValue EOF )
            // InternalElkGraphJson.g:445:1: ruleStringValue EOF
            {
             before(grammarAccess.getStringValueRule()); 
            pushFollow(FOLLOW_1);
            ruleStringValue();

            state._fsp--;

             after(grammarAccess.getStringValueRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleStringValue"


    // $ANTLR start "ruleStringValue"
    // InternalElkGraphJson.g:452:1: ruleStringValue : ( RULE_STRING ) ;
    public final void ruleStringValue() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:456:2: ( ( RULE_STRING ) )
            // InternalElkGraphJson.g:457:2: ( RULE_STRING )
            {
            // InternalElkGraphJson.g:457:2: ( RULE_STRING )
            // InternalElkGraphJson.g:458:3: RULE_STRING
            {
             before(grammarAccess.getStringValueAccess().getSTRINGTerminalRuleCall()); 
            match(input,RULE_STRING,FOLLOW_2); 
             after(grammarAccess.getStringValueAccess().getSTRINGTerminalRuleCall()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleStringValue"


    // $ANTLR start "entryRuleNumberValue"
    // InternalElkGraphJson.g:468:1: entryRuleNumberValue : ruleNumberValue EOF ;
    public final void entryRuleNumberValue() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:469:1: ( ruleNumberValue EOF )
            // InternalElkGraphJson.g:470:1: ruleNumberValue EOF
            {
             before(grammarAccess.getNumberValueRule()); 
            pushFollow(FOLLOW_1);
            ruleNumberValue();

            state._fsp--;

             after(grammarAccess.getNumberValueRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleNumberValue"


    // $ANTLR start "ruleNumberValue"
    // InternalElkGraphJson.g:477:1: ruleNumberValue : ( ( rule__NumberValue__Alternatives ) ) ;
    public final void ruleNumberValue() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:481:2: ( ( ( rule__NumberValue__Alternatives ) ) )
            // InternalElkGraphJson.g:482:2: ( ( rule__NumberValue__Alternatives ) )
            {
            // InternalElkGraphJson.g:482:2: ( ( rule__NumberValue__Alternatives ) )
            // InternalElkGraphJson.g:483:3: ( rule__NumberValue__Alternatives )
            {
             before(grammarAccess.getNumberValueAccess().getAlternatives()); 
            // InternalElkGraphJson.g:484:3: ( rule__NumberValue__Alternatives )
            // InternalElkGraphJson.g:484:4: rule__NumberValue__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__NumberValue__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getNumberValueAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleNumberValue"


    // $ANTLR start "entryRuleBooleanValue"
    // InternalElkGraphJson.g:493:1: entryRuleBooleanValue : ruleBooleanValue EOF ;
    public final void entryRuleBooleanValue() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:494:1: ( ruleBooleanValue EOF )
            // InternalElkGraphJson.g:495:1: ruleBooleanValue EOF
            {
             before(grammarAccess.getBooleanValueRule()); 
            pushFollow(FOLLOW_1);
            ruleBooleanValue();

            state._fsp--;

             after(grammarAccess.getBooleanValueRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleBooleanValue"


    // $ANTLR start "ruleBooleanValue"
    // InternalElkGraphJson.g:502:1: ruleBooleanValue : ( ( rule__BooleanValue__Alternatives ) ) ;
    public final void ruleBooleanValue() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:506:2: ( ( ( rule__BooleanValue__Alternatives ) ) )
            // InternalElkGraphJson.g:507:2: ( ( rule__BooleanValue__Alternatives ) )
            {
            // InternalElkGraphJson.g:507:2: ( ( rule__BooleanValue__Alternatives ) )
            // InternalElkGraphJson.g:508:3: ( rule__BooleanValue__Alternatives )
            {
             before(grammarAccess.getBooleanValueAccess().getAlternatives()); 
            // InternalElkGraphJson.g:509:3: ( rule__BooleanValue__Alternatives )
            // InternalElkGraphJson.g:509:4: rule__BooleanValue__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__BooleanValue__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getBooleanValueAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleBooleanValue"


    // $ANTLR start "entryRuleNumber"
    // InternalElkGraphJson.g:518:1: entryRuleNumber : ruleNumber EOF ;
    public final void entryRuleNumber() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:519:1: ( ruleNumber EOF )
            // InternalElkGraphJson.g:520:1: ruleNumber EOF
            {
             before(grammarAccess.getNumberRule()); 
            pushFollow(FOLLOW_1);
            ruleNumber();

            state._fsp--;

             after(grammarAccess.getNumberRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleNumber"


    // $ANTLR start "ruleNumber"
    // InternalElkGraphJson.g:527:1: ruleNumber : ( ( rule__Number__Alternatives ) ) ;
    public final void ruleNumber() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:531:2: ( ( ( rule__Number__Alternatives ) ) )
            // InternalElkGraphJson.g:532:2: ( ( rule__Number__Alternatives ) )
            {
            // InternalElkGraphJson.g:532:2: ( ( rule__Number__Alternatives ) )
            // InternalElkGraphJson.g:533:3: ( rule__Number__Alternatives )
            {
             before(grammarAccess.getNumberAccess().getAlternatives()); 
            // InternalElkGraphJson.g:534:3: ( rule__Number__Alternatives )
            // InternalElkGraphJson.g:534:4: rule__Number__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__Number__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getNumberAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleNumber"


    // $ANTLR start "entryRuleJsonObject"
    // InternalElkGraphJson.g:543:1: entryRuleJsonObject : ruleJsonObject EOF ;
    public final void entryRuleJsonObject() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:544:1: ( ruleJsonObject EOF )
            // InternalElkGraphJson.g:545:1: ruleJsonObject EOF
            {
             before(grammarAccess.getJsonObjectRule()); 
            pushFollow(FOLLOW_1);
            ruleJsonObject();

            state._fsp--;

             after(grammarAccess.getJsonObjectRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleJsonObject"


    // $ANTLR start "ruleJsonObject"
    // InternalElkGraphJson.g:552:1: ruleJsonObject : ( ( rule__JsonObject__Group__0 ) ) ;
    public final void ruleJsonObject() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:556:2: ( ( ( rule__JsonObject__Group__0 ) ) )
            // InternalElkGraphJson.g:557:2: ( ( rule__JsonObject__Group__0 ) )
            {
            // InternalElkGraphJson.g:557:2: ( ( rule__JsonObject__Group__0 ) )
            // InternalElkGraphJson.g:558:3: ( rule__JsonObject__Group__0 )
            {
             before(grammarAccess.getJsonObjectAccess().getGroup()); 
            // InternalElkGraphJson.g:559:3: ( rule__JsonObject__Group__0 )
            // InternalElkGraphJson.g:559:4: rule__JsonObject__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__JsonObject__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getJsonObjectAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleJsonObject"


    // $ANTLR start "entryRuleJsonArray"
    // InternalElkGraphJson.g:568:1: entryRuleJsonArray : ruleJsonArray EOF ;
    public final void entryRuleJsonArray() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:569:1: ( ruleJsonArray EOF )
            // InternalElkGraphJson.g:570:1: ruleJsonArray EOF
            {
             before(grammarAccess.getJsonArrayRule()); 
            pushFollow(FOLLOW_1);
            ruleJsonArray();

            state._fsp--;

             after(grammarAccess.getJsonArrayRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleJsonArray"


    // $ANTLR start "ruleJsonArray"
    // InternalElkGraphJson.g:577:1: ruleJsonArray : ( ( rule__JsonArray__Group__0 ) ) ;
    public final void ruleJsonArray() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:581:2: ( ( ( rule__JsonArray__Group__0 ) ) )
            // InternalElkGraphJson.g:582:2: ( ( rule__JsonArray__Group__0 ) )
            {
            // InternalElkGraphJson.g:582:2: ( ( rule__JsonArray__Group__0 ) )
            // InternalElkGraphJson.g:583:3: ( rule__JsonArray__Group__0 )
            {
             before(grammarAccess.getJsonArrayAccess().getGroup()); 
            // InternalElkGraphJson.g:584:3: ( rule__JsonArray__Group__0 )
            // InternalElkGraphJson.g:584:4: rule__JsonArray__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__JsonArray__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getJsonArrayAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleJsonArray"


    // $ANTLR start "entryRuleJsonMember"
    // InternalElkGraphJson.g:593:1: entryRuleJsonMember : ruleJsonMember EOF ;
    public final void entryRuleJsonMember() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:594:1: ( ruleJsonMember EOF )
            // InternalElkGraphJson.g:595:1: ruleJsonMember EOF
            {
             before(grammarAccess.getJsonMemberRule()); 
            pushFollow(FOLLOW_1);
            ruleJsonMember();

            state._fsp--;

             after(grammarAccess.getJsonMemberRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleJsonMember"


    // $ANTLR start "ruleJsonMember"
    // InternalElkGraphJson.g:602:1: ruleJsonMember : ( ( rule__JsonMember__Group__0 ) ) ;
    public final void ruleJsonMember() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:606:2: ( ( ( rule__JsonMember__Group__0 ) ) )
            // InternalElkGraphJson.g:607:2: ( ( rule__JsonMember__Group__0 ) )
            {
            // InternalElkGraphJson.g:607:2: ( ( rule__JsonMember__Group__0 ) )
            // InternalElkGraphJson.g:608:3: ( rule__JsonMember__Group__0 )
            {
             before(grammarAccess.getJsonMemberAccess().getGroup()); 
            // InternalElkGraphJson.g:609:3: ( rule__JsonMember__Group__0 )
            // InternalElkGraphJson.g:609:4: rule__JsonMember__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__JsonMember__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getJsonMemberAccess().getGroup()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleJsonMember"


    // $ANTLR start "entryRuleJsonValue"
    // InternalElkGraphJson.g:618:1: entryRuleJsonValue : ruleJsonValue EOF ;
    public final void entryRuleJsonValue() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:619:1: ( ruleJsonValue EOF )
            // InternalElkGraphJson.g:620:1: ruleJsonValue EOF
            {
             before(grammarAccess.getJsonValueRule()); 
            pushFollow(FOLLOW_1);
            ruleJsonValue();

            state._fsp--;

             after(grammarAccess.getJsonValueRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleJsonValue"


    // $ANTLR start "ruleJsonValue"
    // InternalElkGraphJson.g:627:1: ruleJsonValue : ( ( rule__JsonValue__Alternatives ) ) ;
    public final void ruleJsonValue() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:631:2: ( ( ( rule__JsonValue__Alternatives ) ) )
            // InternalElkGraphJson.g:632:2: ( ( rule__JsonValue__Alternatives ) )
            {
            // InternalElkGraphJson.g:632:2: ( ( rule__JsonValue__Alternatives ) )
            // InternalElkGraphJson.g:633:3: ( rule__JsonValue__Alternatives )
            {
             before(grammarAccess.getJsonValueAccess().getAlternatives()); 
            // InternalElkGraphJson.g:634:3: ( rule__JsonValue__Alternatives )
            // InternalElkGraphJson.g:634:4: rule__JsonValue__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__JsonValue__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getJsonValueAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleJsonValue"


    // $ANTLR start "entryRuleKeyChildren"
    // InternalElkGraphJson.g:643:1: entryRuleKeyChildren : ruleKeyChildren EOF ;
    public final void entryRuleKeyChildren() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:644:1: ( ruleKeyChildren EOF )
            // InternalElkGraphJson.g:645:1: ruleKeyChildren EOF
            {
             before(grammarAccess.getKeyChildrenRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyChildren();

            state._fsp--;

             after(grammarAccess.getKeyChildrenRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyChildren"


    // $ANTLR start "ruleKeyChildren"
    // InternalElkGraphJson.g:652:1: ruleKeyChildren : ( ( rule__KeyChildren__Alternatives ) ) ;
    public final void ruleKeyChildren() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:656:2: ( ( ( rule__KeyChildren__Alternatives ) ) )
            // InternalElkGraphJson.g:657:2: ( ( rule__KeyChildren__Alternatives ) )
            {
            // InternalElkGraphJson.g:657:2: ( ( rule__KeyChildren__Alternatives ) )
            // InternalElkGraphJson.g:658:3: ( rule__KeyChildren__Alternatives )
            {
             before(grammarAccess.getKeyChildrenAccess().getAlternatives()); 
            // InternalElkGraphJson.g:659:3: ( rule__KeyChildren__Alternatives )
            // InternalElkGraphJson.g:659:4: rule__KeyChildren__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyChildren__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyChildrenAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyChildren"


    // $ANTLR start "entryRuleKeyPorts"
    // InternalElkGraphJson.g:668:1: entryRuleKeyPorts : ruleKeyPorts EOF ;
    public final void entryRuleKeyPorts() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:669:1: ( ruleKeyPorts EOF )
            // InternalElkGraphJson.g:670:1: ruleKeyPorts EOF
            {
             before(grammarAccess.getKeyPortsRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyPorts();

            state._fsp--;

             after(grammarAccess.getKeyPortsRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyPorts"


    // $ANTLR start "ruleKeyPorts"
    // InternalElkGraphJson.g:677:1: ruleKeyPorts : ( ( rule__KeyPorts__Alternatives ) ) ;
    public final void ruleKeyPorts() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:681:2: ( ( ( rule__KeyPorts__Alternatives ) ) )
            // InternalElkGraphJson.g:682:2: ( ( rule__KeyPorts__Alternatives ) )
            {
            // InternalElkGraphJson.g:682:2: ( ( rule__KeyPorts__Alternatives ) )
            // InternalElkGraphJson.g:683:3: ( rule__KeyPorts__Alternatives )
            {
             before(grammarAccess.getKeyPortsAccess().getAlternatives()); 
            // InternalElkGraphJson.g:684:3: ( rule__KeyPorts__Alternatives )
            // InternalElkGraphJson.g:684:4: rule__KeyPorts__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyPorts__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyPortsAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyPorts"


    // $ANTLR start "entryRuleKeyLabels"
    // InternalElkGraphJson.g:693:1: entryRuleKeyLabels : ruleKeyLabels EOF ;
    public final void entryRuleKeyLabels() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:694:1: ( ruleKeyLabels EOF )
            // InternalElkGraphJson.g:695:1: ruleKeyLabels EOF
            {
             before(grammarAccess.getKeyLabelsRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyLabels();

            state._fsp--;

             after(grammarAccess.getKeyLabelsRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyLabels"


    // $ANTLR start "ruleKeyLabels"
    // InternalElkGraphJson.g:702:1: ruleKeyLabels : ( ( rule__KeyLabels__Alternatives ) ) ;
    public final void ruleKeyLabels() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:706:2: ( ( ( rule__KeyLabels__Alternatives ) ) )
            // InternalElkGraphJson.g:707:2: ( ( rule__KeyLabels__Alternatives ) )
            {
            // InternalElkGraphJson.g:707:2: ( ( rule__KeyLabels__Alternatives ) )
            // InternalElkGraphJson.g:708:3: ( rule__KeyLabels__Alternatives )
            {
             before(grammarAccess.getKeyLabelsAccess().getAlternatives()); 
            // InternalElkGraphJson.g:709:3: ( rule__KeyLabels__Alternatives )
            // InternalElkGraphJson.g:709:4: rule__KeyLabels__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyLabels__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyLabelsAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyLabels"


    // $ANTLR start "entryRuleKeyEdges"
    // InternalElkGraphJson.g:718:1: entryRuleKeyEdges : ruleKeyEdges EOF ;
    public final void entryRuleKeyEdges() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:719:1: ( ruleKeyEdges EOF )
            // InternalElkGraphJson.g:720:1: ruleKeyEdges EOF
            {
             before(grammarAccess.getKeyEdgesRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyEdges();

            state._fsp--;

             after(grammarAccess.getKeyEdgesRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyEdges"


    // $ANTLR start "ruleKeyEdges"
    // InternalElkGraphJson.g:727:1: ruleKeyEdges : ( ( rule__KeyEdges__Alternatives ) ) ;
    public final void ruleKeyEdges() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:731:2: ( ( ( rule__KeyEdges__Alternatives ) ) )
            // InternalElkGraphJson.g:732:2: ( ( rule__KeyEdges__Alternatives ) )
            {
            // InternalElkGraphJson.g:732:2: ( ( rule__KeyEdges__Alternatives ) )
            // InternalElkGraphJson.g:733:3: ( rule__KeyEdges__Alternatives )
            {
             before(grammarAccess.getKeyEdgesAccess().getAlternatives()); 
            // InternalElkGraphJson.g:734:3: ( rule__KeyEdges__Alternatives )
            // InternalElkGraphJson.g:734:4: rule__KeyEdges__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyEdges__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyEdgesAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyEdges"


    // $ANTLR start "entryRuleKeyLayoutOptions"
    // InternalElkGraphJson.g:743:1: entryRuleKeyLayoutOptions : ruleKeyLayoutOptions EOF ;
    public final void entryRuleKeyLayoutOptions() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:744:1: ( ruleKeyLayoutOptions EOF )
            // InternalElkGraphJson.g:745:1: ruleKeyLayoutOptions EOF
            {
             before(grammarAccess.getKeyLayoutOptionsRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyLayoutOptions();

            state._fsp--;

             after(grammarAccess.getKeyLayoutOptionsRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyLayoutOptions"


    // $ANTLR start "ruleKeyLayoutOptions"
    // InternalElkGraphJson.g:752:1: ruleKeyLayoutOptions : ( ( rule__KeyLayoutOptions__Alternatives ) ) ;
    public final void ruleKeyLayoutOptions() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:756:2: ( ( ( rule__KeyLayoutOptions__Alternatives ) ) )
            // InternalElkGraphJson.g:757:2: ( ( rule__KeyLayoutOptions__Alternatives ) )
            {
            // InternalElkGraphJson.g:757:2: ( ( rule__KeyLayoutOptions__Alternatives ) )
            // InternalElkGraphJson.g:758:3: ( rule__KeyLayoutOptions__Alternatives )
            {
             before(grammarAccess.getKeyLayoutOptionsAccess().getAlternatives()); 
            // InternalElkGraphJson.g:759:3: ( rule__KeyLayoutOptions__Alternatives )
            // InternalElkGraphJson.g:759:4: rule__KeyLayoutOptions__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyLayoutOptions__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyLayoutOptionsAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyLayoutOptions"


    // $ANTLR start "entryRuleKeyId"
    // InternalElkGraphJson.g:768:1: entryRuleKeyId : ruleKeyId EOF ;
    public final void entryRuleKeyId() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:769:1: ( ruleKeyId EOF )
            // InternalElkGraphJson.g:770:1: ruleKeyId EOF
            {
             before(grammarAccess.getKeyIdRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyId();

            state._fsp--;

             after(grammarAccess.getKeyIdRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyId"


    // $ANTLR start "ruleKeyId"
    // InternalElkGraphJson.g:777:1: ruleKeyId : ( ( rule__KeyId__Alternatives ) ) ;
    public final void ruleKeyId() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:781:2: ( ( ( rule__KeyId__Alternatives ) ) )
            // InternalElkGraphJson.g:782:2: ( ( rule__KeyId__Alternatives ) )
            {
            // InternalElkGraphJson.g:782:2: ( ( rule__KeyId__Alternatives ) )
            // InternalElkGraphJson.g:783:3: ( rule__KeyId__Alternatives )
            {
             before(grammarAccess.getKeyIdAccess().getAlternatives()); 
            // InternalElkGraphJson.g:784:3: ( rule__KeyId__Alternatives )
            // InternalElkGraphJson.g:784:4: rule__KeyId__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyId__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyIdAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyId"


    // $ANTLR start "entryRuleKeyX"
    // InternalElkGraphJson.g:793:1: entryRuleKeyX : ruleKeyX EOF ;
    public final void entryRuleKeyX() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:794:1: ( ruleKeyX EOF )
            // InternalElkGraphJson.g:795:1: ruleKeyX EOF
            {
             before(grammarAccess.getKeyXRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyX();

            state._fsp--;

             after(grammarAccess.getKeyXRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyX"


    // $ANTLR start "ruleKeyX"
    // InternalElkGraphJson.g:802:1: ruleKeyX : ( ( rule__KeyX__Alternatives ) ) ;
    public final void ruleKeyX() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:806:2: ( ( ( rule__KeyX__Alternatives ) ) )
            // InternalElkGraphJson.g:807:2: ( ( rule__KeyX__Alternatives ) )
            {
            // InternalElkGraphJson.g:807:2: ( ( rule__KeyX__Alternatives ) )
            // InternalElkGraphJson.g:808:3: ( rule__KeyX__Alternatives )
            {
             before(grammarAccess.getKeyXAccess().getAlternatives()); 
            // InternalElkGraphJson.g:809:3: ( rule__KeyX__Alternatives )
            // InternalElkGraphJson.g:809:4: rule__KeyX__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyX__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyXAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyX"


    // $ANTLR start "entryRuleKeyY"
    // InternalElkGraphJson.g:818:1: entryRuleKeyY : ruleKeyY EOF ;
    public final void entryRuleKeyY() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:819:1: ( ruleKeyY EOF )
            // InternalElkGraphJson.g:820:1: ruleKeyY EOF
            {
             before(grammarAccess.getKeyYRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyY();

            state._fsp--;

             after(grammarAccess.getKeyYRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyY"


    // $ANTLR start "ruleKeyY"
    // InternalElkGraphJson.g:827:1: ruleKeyY : ( ( rule__KeyY__Alternatives ) ) ;
    public final void ruleKeyY() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:831:2: ( ( ( rule__KeyY__Alternatives ) ) )
            // InternalElkGraphJson.g:832:2: ( ( rule__KeyY__Alternatives ) )
            {
            // InternalElkGraphJson.g:832:2: ( ( rule__KeyY__Alternatives ) )
            // InternalElkGraphJson.g:833:3: ( rule__KeyY__Alternatives )
            {
             before(grammarAccess.getKeyYAccess().getAlternatives()); 
            // InternalElkGraphJson.g:834:3: ( rule__KeyY__Alternatives )
            // InternalElkGraphJson.g:834:4: rule__KeyY__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyY__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyYAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyY"


    // $ANTLR start "entryRuleKeyWidth"
    // InternalElkGraphJson.g:843:1: entryRuleKeyWidth : ruleKeyWidth EOF ;
    public final void entryRuleKeyWidth() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:844:1: ( ruleKeyWidth EOF )
            // InternalElkGraphJson.g:845:1: ruleKeyWidth EOF
            {
             before(grammarAccess.getKeyWidthRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyWidth();

            state._fsp--;

             after(grammarAccess.getKeyWidthRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyWidth"


    // $ANTLR start "ruleKeyWidth"
    // InternalElkGraphJson.g:852:1: ruleKeyWidth : ( ( rule__KeyWidth__Alternatives ) ) ;
    public final void ruleKeyWidth() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:856:2: ( ( ( rule__KeyWidth__Alternatives ) ) )
            // InternalElkGraphJson.g:857:2: ( ( rule__KeyWidth__Alternatives ) )
            {
            // InternalElkGraphJson.g:857:2: ( ( rule__KeyWidth__Alternatives ) )
            // InternalElkGraphJson.g:858:3: ( rule__KeyWidth__Alternatives )
            {
             before(grammarAccess.getKeyWidthAccess().getAlternatives()); 
            // InternalElkGraphJson.g:859:3: ( rule__KeyWidth__Alternatives )
            // InternalElkGraphJson.g:859:4: rule__KeyWidth__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyWidth__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyWidthAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyWidth"


    // $ANTLR start "entryRuleKeyHeight"
    // InternalElkGraphJson.g:868:1: entryRuleKeyHeight : ruleKeyHeight EOF ;
    public final void entryRuleKeyHeight() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:869:1: ( ruleKeyHeight EOF )
            // InternalElkGraphJson.g:870:1: ruleKeyHeight EOF
            {
             before(grammarAccess.getKeyHeightRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyHeight();

            state._fsp--;

             after(grammarAccess.getKeyHeightRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyHeight"


    // $ANTLR start "ruleKeyHeight"
    // InternalElkGraphJson.g:877:1: ruleKeyHeight : ( ( rule__KeyHeight__Alternatives ) ) ;
    public final void ruleKeyHeight() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:881:2: ( ( ( rule__KeyHeight__Alternatives ) ) )
            // InternalElkGraphJson.g:882:2: ( ( rule__KeyHeight__Alternatives ) )
            {
            // InternalElkGraphJson.g:882:2: ( ( rule__KeyHeight__Alternatives ) )
            // InternalElkGraphJson.g:883:3: ( rule__KeyHeight__Alternatives )
            {
             before(grammarAccess.getKeyHeightAccess().getAlternatives()); 
            // InternalElkGraphJson.g:884:3: ( rule__KeyHeight__Alternatives )
            // InternalElkGraphJson.g:884:4: rule__KeyHeight__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyHeight__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyHeightAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyHeight"


    // $ANTLR start "entryRuleKeySources"
    // InternalElkGraphJson.g:893:1: entryRuleKeySources : ruleKeySources EOF ;
    public final void entryRuleKeySources() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:894:1: ( ruleKeySources EOF )
            // InternalElkGraphJson.g:895:1: ruleKeySources EOF
            {
             before(grammarAccess.getKeySourcesRule()); 
            pushFollow(FOLLOW_1);
            ruleKeySources();

            state._fsp--;

             after(grammarAccess.getKeySourcesRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeySources"


    // $ANTLR start "ruleKeySources"
    // InternalElkGraphJson.g:902:1: ruleKeySources : ( ( rule__KeySources__Alternatives ) ) ;
    public final void ruleKeySources() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:906:2: ( ( ( rule__KeySources__Alternatives ) ) )
            // InternalElkGraphJson.g:907:2: ( ( rule__KeySources__Alternatives ) )
            {
            // InternalElkGraphJson.g:907:2: ( ( rule__KeySources__Alternatives ) )
            // InternalElkGraphJson.g:908:3: ( rule__KeySources__Alternatives )
            {
             before(grammarAccess.getKeySourcesAccess().getAlternatives()); 
            // InternalElkGraphJson.g:909:3: ( rule__KeySources__Alternatives )
            // InternalElkGraphJson.g:909:4: rule__KeySources__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeySources__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeySourcesAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeySources"


    // $ANTLR start "entryRuleKeyTargets"
    // InternalElkGraphJson.g:918:1: entryRuleKeyTargets : ruleKeyTargets EOF ;
    public final void entryRuleKeyTargets() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:919:1: ( ruleKeyTargets EOF )
            // InternalElkGraphJson.g:920:1: ruleKeyTargets EOF
            {
             before(grammarAccess.getKeyTargetsRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyTargets();

            state._fsp--;

             after(grammarAccess.getKeyTargetsRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyTargets"


    // $ANTLR start "ruleKeyTargets"
    // InternalElkGraphJson.g:927:1: ruleKeyTargets : ( ( rule__KeyTargets__Alternatives ) ) ;
    public final void ruleKeyTargets() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:931:2: ( ( ( rule__KeyTargets__Alternatives ) ) )
            // InternalElkGraphJson.g:932:2: ( ( rule__KeyTargets__Alternatives ) )
            {
            // InternalElkGraphJson.g:932:2: ( ( rule__KeyTargets__Alternatives ) )
            // InternalElkGraphJson.g:933:3: ( rule__KeyTargets__Alternatives )
            {
             before(grammarAccess.getKeyTargetsAccess().getAlternatives()); 
            // InternalElkGraphJson.g:934:3: ( rule__KeyTargets__Alternatives )
            // InternalElkGraphJson.g:934:4: rule__KeyTargets__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyTargets__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyTargetsAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyTargets"


    // $ANTLR start "entryRuleKeyText"
    // InternalElkGraphJson.g:943:1: entryRuleKeyText : ruleKeyText EOF ;
    public final void entryRuleKeyText() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:944:1: ( ruleKeyText EOF )
            // InternalElkGraphJson.g:945:1: ruleKeyText EOF
            {
             before(grammarAccess.getKeyTextRule()); 
            pushFollow(FOLLOW_1);
            ruleKeyText();

            state._fsp--;

             after(grammarAccess.getKeyTextRule()); 
            match(input,EOF,FOLLOW_2); 

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleKeyText"


    // $ANTLR start "ruleKeyText"
    // InternalElkGraphJson.g:952:1: ruleKeyText : ( ( rule__KeyText__Alternatives ) ) ;
    public final void ruleKeyText() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:956:2: ( ( ( rule__KeyText__Alternatives ) ) )
            // InternalElkGraphJson.g:957:2: ( ( rule__KeyText__Alternatives ) )
            {
            // InternalElkGraphJson.g:957:2: ( ( rule__KeyText__Alternatives ) )
            // InternalElkGraphJson.g:958:3: ( rule__KeyText__Alternatives )
            {
             before(grammarAccess.getKeyTextAccess().getAlternatives()); 
            // InternalElkGraphJson.g:959:3: ( rule__KeyText__Alternatives )
            // InternalElkGraphJson.g:959:4: rule__KeyText__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__KeyText__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getKeyTextAccess().getAlternatives()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleKeyText"


    // $ANTLR start "entryRuleListValue"
    // InternalElkGraphJson.g:968:1: entryRuleListValue : ruleListValue EOF ;
    public final void entryRuleListValue() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:969:1: ( ruleListValue EOF )
            // InternalElkGraphJson.g:970:1: ruleListValue EOF
            {
             before(grammarAccess.getListValueRule());
            pushFollow(FOLLOW_1);
            ruleListValue();

            state._fsp--;

             after(grammarAccess.getListValueRule());
            match(input,EOF,FOLLOW_2);

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleListValue"


    // $ANTLR start "ruleListValue"
    // InternalElkGraphJson.g:977:1: ruleListValue : ( ( rule__ListValue__Group__0 ) ) ;
    public final void ruleListValue() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:981:2: ( ( ( rule__ListValue__Group__0 ) ) )
            // InternalElkGraphJson.g:982:2: ( ( rule__ListValue__Group__0 ) )
            {
            // InternalElkGraphJson.g:982:2: ( ( rule__ListValue__Group__0 ) )
            // InternalElkGraphJson.g:983:3: ( rule__ListValue__Group__0 )
            {
             before(grammarAccess.getListValueAccess().getGroup());
            // InternalElkGraphJson.g:984:3: ( rule__ListValue__Group__0 )
            // InternalElkGraphJson.g:984:4: rule__ListValue__Group__0
            {
            pushFollow(FOLLOW_2);
            rule__ListValue__Group__0();

            state._fsp--;


            }

             after(grammarAccess.getListValueAccess().getGroup());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleListValue"


    // $ANTLR start "entryRuleListElement"
    // InternalElkGraphJson.g:993:1: entryRuleListElement : ruleListElement EOF ;
    public final void entryRuleListElement() throws RecognitionException {
        try {
            // InternalElkGraphJson.g:994:1: ( ruleListElement EOF )
            // InternalElkGraphJson.g:995:1: ruleListElement EOF
            {
             before(grammarAccess.getListElementRule());
            pushFollow(FOLLOW_1);
            ruleListElement();

            state._fsp--;

             after(grammarAccess.getListElementRule());
            match(input,EOF,FOLLOW_2);

            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {
        }
        return ;
    }
    // $ANTLR end "entryRuleListElement"


    // $ANTLR start "ruleListElement"
    // InternalElkGraphJson.g:1002:1: ruleListElement : ( ( rule__ListElement__Alternatives ) ) ;
    public final void ruleListElement() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:1006:2: ( ( ( rule__ListElement__Alternatives ) ) )
            // InternalElkGraphJson.g:1007:2: ( ( rule__ListElement__Alternatives ) )
            {
            // InternalElkGraphJson.g:1007:2: ( ( rule__ListElement__Alternatives ) )
            // InternalElkGraphJson.g:1008:3: ( rule__ListElement__Alternatives )
            {
             before(grammarAccess.getListElementAccess().getAlternatives());
            // InternalElkGraphJson.g:1009:3: ( rule__ListElement__Alternatives )
            // InternalElkGraphJson.g:1009:4: rule__ListElement__Alternatives
            {
            pushFollow(FOLLOW_2);
            rule__ListElement__Alternatives();

            state._fsp--;


            }

             after(grammarAccess.getListElementAccess().getAlternatives());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "ruleListElement"


    // $ANTLR start "rule__NodeElement__Alternatives"
    // InternalElkGraphJson.g:1017:1: rule__NodeElement__Alternatives : ( ( ruleElkId ) | ( ruleShapeElement ) | ( ( rule__NodeElement__Group_2__0 ) ) | ( ( rule__NodeElement__Group_3__0 ) ) | ( ( rule__NodeElement__Group_4__0 ) ) | ( ( rule__NodeElement__Group_5__0 ) ) | ( ( rule__NodeElement__Group_6__0 ) ) | ( ruleJsonMember ) );
    public final void rule__NodeElement__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1021:1: ( ( ruleElkId ) | ( ruleShapeElement ) | ( ( rule__NodeElement__Group_2__0 ) ) | ( ( rule__NodeElement__Group_3__0 ) ) | ( ( rule__NodeElement__Group_4__0 ) ) | ( ( rule__NodeElement__Group_5__0 ) ) | ( ( rule__NodeElement__Group_6__0 ) ) | ( ruleJsonMember ) )
            int alt1=8;
            switch ( input.LA(1) ) {
            case 34:
            case 35:
            case 36:
                {
                alt1=1;
                }
                break;
            case 37:
            case 38:
            case 39:
            case 40:
            case 41:
            case 42:
            case 43:
            case 44:
            case 45:
            case 46:
            case 47:
            case 48:
                {
                alt1=2;
                }
                break;
            case 16:
            case 17:
            case 18:
                {
                alt1=3;
                }
                break;
            case 19:
            case 20:
            case 21:
                {
                alt1=4;
                }
                break;
            case 22:
            case 23:
            case 24:
                {
                alt1=5;
                }
                break;
            case 25:
            case 26:
            case 27:
                {
                alt1=6;
                }
                break;
            case 28:
            case 29:
            case 30:
            case 31:
            case 32:
            case 33:
                {
                alt1=7;
                }
                break;
            case RULE_STRING:
            case RULE_ID:
                {
                alt1=8;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 1, 0, input);

                throw nvae;
            }

            switch (alt1) {
                case 1 :
                    // InternalElkGraphJson.g:1022:2: ( ruleElkId )
                    {
                    // InternalElkGraphJson.g:1022:2: ( ruleElkId )
                    // InternalElkGraphJson.g:1023:3: ruleElkId
                    {
                     before(grammarAccess.getNodeElementAccess().getElkIdParserRuleCall_0()); 
                    pushFollow(FOLLOW_2);
                    ruleElkId();

                    state._fsp--;

                     after(grammarAccess.getNodeElementAccess().getElkIdParserRuleCall_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1028:2: ( ruleShapeElement )
                    {
                    // InternalElkGraphJson.g:1028:2: ( ruleShapeElement )
                    // InternalElkGraphJson.g:1029:3: ruleShapeElement
                    {
                     before(grammarAccess.getNodeElementAccess().getShapeElementParserRuleCall_1()); 
                    pushFollow(FOLLOW_2);
                    ruleShapeElement();

                    state._fsp--;

                     after(grammarAccess.getNodeElementAccess().getShapeElementParserRuleCall_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1034:2: ( ( rule__NodeElement__Group_2__0 ) )
                    {
                    // InternalElkGraphJson.g:1034:2: ( ( rule__NodeElement__Group_2__0 ) )
                    // InternalElkGraphJson.g:1035:3: ( rule__NodeElement__Group_2__0 )
                    {
                     before(grammarAccess.getNodeElementAccess().getGroup_2()); 
                    // InternalElkGraphJson.g:1036:3: ( rule__NodeElement__Group_2__0 )
                    // InternalElkGraphJson.g:1036:4: rule__NodeElement__Group_2__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__NodeElement__Group_2__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getNodeElementAccess().getGroup_2()); 

                    }


                    }
                    break;
                case 4 :
                    // InternalElkGraphJson.g:1040:2: ( ( rule__NodeElement__Group_3__0 ) )
                    {
                    // InternalElkGraphJson.g:1040:2: ( ( rule__NodeElement__Group_3__0 ) )
                    // InternalElkGraphJson.g:1041:3: ( rule__NodeElement__Group_3__0 )
                    {
                     before(grammarAccess.getNodeElementAccess().getGroup_3()); 
                    // InternalElkGraphJson.g:1042:3: ( rule__NodeElement__Group_3__0 )
                    // InternalElkGraphJson.g:1042:4: rule__NodeElement__Group_3__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__NodeElement__Group_3__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getNodeElementAccess().getGroup_3()); 

                    }


                    }
                    break;
                case 5 :
                    // InternalElkGraphJson.g:1046:2: ( ( rule__NodeElement__Group_4__0 ) )
                    {
                    // InternalElkGraphJson.g:1046:2: ( ( rule__NodeElement__Group_4__0 ) )
                    // InternalElkGraphJson.g:1047:3: ( rule__NodeElement__Group_4__0 )
                    {
                     before(grammarAccess.getNodeElementAccess().getGroup_4()); 
                    // InternalElkGraphJson.g:1048:3: ( rule__NodeElement__Group_4__0 )
                    // InternalElkGraphJson.g:1048:4: rule__NodeElement__Group_4__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__NodeElement__Group_4__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getNodeElementAccess().getGroup_4()); 

                    }


                    }
                    break;
                case 6 :
                    // InternalElkGraphJson.g:1052:2: ( ( rule__NodeElement__Group_5__0 ) )
                    {
                    // InternalElkGraphJson.g:1052:2: ( ( rule__NodeElement__Group_5__0 ) )
                    // InternalElkGraphJson.g:1053:3: ( rule__NodeElement__Group_5__0 )
                    {
                     before(grammarAccess.getNodeElementAccess().getGroup_5()); 
                    // InternalElkGraphJson.g:1054:3: ( rule__NodeElement__Group_5__0 )
                    // InternalElkGraphJson.g:1054:4: rule__NodeElement__Group_5__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__NodeElement__Group_5__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getNodeElementAccess().getGroup_5()); 

                    }


                    }
                    break;
                case 7 :
                    // InternalElkGraphJson.g:1058:2: ( ( rule__NodeElement__Group_6__0 ) )
                    {
                    // InternalElkGraphJson.g:1058:2: ( ( rule__NodeElement__Group_6__0 ) )
                    // InternalElkGraphJson.g:1059:3: ( rule__NodeElement__Group_6__0 )
                    {
                     before(grammarAccess.getNodeElementAccess().getGroup_6()); 
                    // InternalElkGraphJson.g:1060:3: ( rule__NodeElement__Group_6__0 )
                    // InternalElkGraphJson.g:1060:4: rule__NodeElement__Group_6__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__NodeElement__Group_6__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getNodeElementAccess().getGroup_6()); 

                    }


                    }
                    break;
                case 8 :
                    // InternalElkGraphJson.g:1064:2: ( ruleJsonMember )
                    {
                    // InternalElkGraphJson.g:1064:2: ( ruleJsonMember )
                    // InternalElkGraphJson.g:1065:3: ruleJsonMember
                    {
                     before(grammarAccess.getNodeElementAccess().getJsonMemberParserRuleCall_7()); 
                    pushFollow(FOLLOW_2);
                    ruleJsonMember();

                    state._fsp--;

                     after(grammarAccess.getNodeElementAccess().getJsonMemberParserRuleCall_7()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Alternatives"


    // $ANTLR start "rule__PortElement__Alternatives"
    // InternalElkGraphJson.g:1074:1: rule__PortElement__Alternatives : ( ( ruleElkId ) | ( ruleShapeElement ) | ( ( rule__PortElement__Group_2__0 ) ) | ( ( rule__PortElement__Group_3__0 ) ) | ( ruleJsonMember ) );
    public final void rule__PortElement__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1078:1: ( ( ruleElkId ) | ( ruleShapeElement ) | ( ( rule__PortElement__Group_2__0 ) ) | ( ( rule__PortElement__Group_3__0 ) ) | ( ruleJsonMember ) )
            int alt2=5;
            switch ( input.LA(1) ) {
            case 34:
            case 35:
            case 36:
                {
                alt2=1;
                }
                break;
            case 37:
            case 38:
            case 39:
            case 40:
            case 41:
            case 42:
            case 43:
            case 44:
            case 45:
            case 46:
            case 47:
            case 48:
                {
                alt2=2;
                }
                break;
            case 22:
            case 23:
            case 24:
                {
                alt2=3;
                }
                break;
            case 28:
            case 29:
            case 30:
            case 31:
            case 32:
            case 33:
                {
                alt2=4;
                }
                break;
            case RULE_STRING:
            case RULE_ID:
                {
                alt2=5;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 2, 0, input);

                throw nvae;
            }

            switch (alt2) {
                case 1 :
                    // InternalElkGraphJson.g:1079:2: ( ruleElkId )
                    {
                    // InternalElkGraphJson.g:1079:2: ( ruleElkId )
                    // InternalElkGraphJson.g:1080:3: ruleElkId
                    {
                     before(grammarAccess.getPortElementAccess().getElkIdParserRuleCall_0()); 
                    pushFollow(FOLLOW_2);
                    ruleElkId();

                    state._fsp--;

                     after(grammarAccess.getPortElementAccess().getElkIdParserRuleCall_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1085:2: ( ruleShapeElement )
                    {
                    // InternalElkGraphJson.g:1085:2: ( ruleShapeElement )
                    // InternalElkGraphJson.g:1086:3: ruleShapeElement
                    {
                     before(grammarAccess.getPortElementAccess().getShapeElementParserRuleCall_1()); 
                    pushFollow(FOLLOW_2);
                    ruleShapeElement();

                    state._fsp--;

                     after(grammarAccess.getPortElementAccess().getShapeElementParserRuleCall_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1091:2: ( ( rule__PortElement__Group_2__0 ) )
                    {
                    // InternalElkGraphJson.g:1091:2: ( ( rule__PortElement__Group_2__0 ) )
                    // InternalElkGraphJson.g:1092:3: ( rule__PortElement__Group_2__0 )
                    {
                     before(grammarAccess.getPortElementAccess().getGroup_2()); 
                    // InternalElkGraphJson.g:1093:3: ( rule__PortElement__Group_2__0 )
                    // InternalElkGraphJson.g:1093:4: rule__PortElement__Group_2__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__PortElement__Group_2__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getPortElementAccess().getGroup_2()); 

                    }


                    }
                    break;
                case 4 :
                    // InternalElkGraphJson.g:1097:2: ( ( rule__PortElement__Group_3__0 ) )
                    {
                    // InternalElkGraphJson.g:1097:2: ( ( rule__PortElement__Group_3__0 ) )
                    // InternalElkGraphJson.g:1098:3: ( rule__PortElement__Group_3__0 )
                    {
                     before(grammarAccess.getPortElementAccess().getGroup_3()); 
                    // InternalElkGraphJson.g:1099:3: ( rule__PortElement__Group_3__0 )
                    // InternalElkGraphJson.g:1099:4: rule__PortElement__Group_3__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__PortElement__Group_3__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getPortElementAccess().getGroup_3()); 

                    }


                    }
                    break;
                case 5 :
                    // InternalElkGraphJson.g:1103:2: ( ruleJsonMember )
                    {
                    // InternalElkGraphJson.g:1103:2: ( ruleJsonMember )
                    // InternalElkGraphJson.g:1104:3: ruleJsonMember
                    {
                     before(grammarAccess.getPortElementAccess().getJsonMemberParserRuleCall_4()); 
                    pushFollow(FOLLOW_2);
                    ruleJsonMember();

                    state._fsp--;

                     after(grammarAccess.getPortElementAccess().getJsonMemberParserRuleCall_4()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Alternatives"


    // $ANTLR start "rule__LabelElement__Alternatives"
    // InternalElkGraphJson.g:1113:1: rule__LabelElement__Alternatives : ( ( ruleElkId ) | ( ruleShapeElement ) | ( ( rule__LabelElement__Group_2__0 ) ) | ( ( rule__LabelElement__Group_3__0 ) ) | ( ( rule__LabelElement__Group_4__0 ) ) | ( ruleJsonMember ) );
    public final void rule__LabelElement__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1117:1: ( ( ruleElkId ) | ( ruleShapeElement ) | ( ( rule__LabelElement__Group_2__0 ) ) | ( ( rule__LabelElement__Group_3__0 ) ) | ( ( rule__LabelElement__Group_4__0 ) ) | ( ruleJsonMember ) )
            int alt3=6;
            switch ( input.LA(1) ) {
            case 34:
            case 35:
            case 36:
                {
                alt3=1;
                }
                break;
            case 37:
            case 38:
            case 39:
            case 40:
            case 41:
            case 42:
            case 43:
            case 44:
            case 45:
            case 46:
            case 47:
            case 48:
                {
                alt3=2;
                }
                break;
            case 55:
            case 56:
            case 57:
                {
                alt3=3;
                }
                break;
            case 22:
            case 23:
            case 24:
                {
                alt3=4;
                }
                break;
            case 28:
            case 29:
            case 30:
            case 31:
            case 32:
            case 33:
                {
                alt3=5;
                }
                break;
            case RULE_STRING:
            case RULE_ID:
                {
                alt3=6;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 3, 0, input);

                throw nvae;
            }

            switch (alt3) {
                case 1 :
                    // InternalElkGraphJson.g:1118:2: ( ruleElkId )
                    {
                    // InternalElkGraphJson.g:1118:2: ( ruleElkId )
                    // InternalElkGraphJson.g:1119:3: ruleElkId
                    {
                     before(grammarAccess.getLabelElementAccess().getElkIdParserRuleCall_0()); 
                    pushFollow(FOLLOW_2);
                    ruleElkId();

                    state._fsp--;

                     after(grammarAccess.getLabelElementAccess().getElkIdParserRuleCall_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1124:2: ( ruleShapeElement )
                    {
                    // InternalElkGraphJson.g:1124:2: ( ruleShapeElement )
                    // InternalElkGraphJson.g:1125:3: ruleShapeElement
                    {
                     before(grammarAccess.getLabelElementAccess().getShapeElementParserRuleCall_1()); 
                    pushFollow(FOLLOW_2);
                    ruleShapeElement();

                    state._fsp--;

                     after(grammarAccess.getLabelElementAccess().getShapeElementParserRuleCall_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1130:2: ( ( rule__LabelElement__Group_2__0 ) )
                    {
                    // InternalElkGraphJson.g:1130:2: ( ( rule__LabelElement__Group_2__0 ) )
                    // InternalElkGraphJson.g:1131:3: ( rule__LabelElement__Group_2__0 )
                    {
                     before(grammarAccess.getLabelElementAccess().getGroup_2()); 
                    // InternalElkGraphJson.g:1132:3: ( rule__LabelElement__Group_2__0 )
                    // InternalElkGraphJson.g:1132:4: rule__LabelElement__Group_2__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__LabelElement__Group_2__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getLabelElementAccess().getGroup_2()); 

                    }


                    }
                    break;
                case 4 :
                    // InternalElkGraphJson.g:1136:2: ( ( rule__LabelElement__Group_3__0 ) )
                    {
                    // InternalElkGraphJson.g:1136:2: ( ( rule__LabelElement__Group_3__0 ) )
                    // InternalElkGraphJson.g:1137:3: ( rule__LabelElement__Group_3__0 )
                    {
                     before(grammarAccess.getLabelElementAccess().getGroup_3()); 
                    // InternalElkGraphJson.g:1138:3: ( rule__LabelElement__Group_3__0 )
                    // InternalElkGraphJson.g:1138:4: rule__LabelElement__Group_3__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__LabelElement__Group_3__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getLabelElementAccess().getGroup_3()); 

                    }


                    }
                    break;
                case 5 :
                    // InternalElkGraphJson.g:1142:2: ( ( rule__LabelElement__Group_4__0 ) )
                    {
                    // InternalElkGraphJson.g:1142:2: ( ( rule__LabelElement__Group_4__0 ) )
                    // InternalElkGraphJson.g:1143:3: ( rule__LabelElement__Group_4__0 )
                    {
                     before(grammarAccess.getLabelElementAccess().getGroup_4()); 
                    // InternalElkGraphJson.g:1144:3: ( rule__LabelElement__Group_4__0 )
                    // InternalElkGraphJson.g:1144:4: rule__LabelElement__Group_4__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__LabelElement__Group_4__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getLabelElementAccess().getGroup_4()); 

                    }


                    }
                    break;
                case 6 :
                    // InternalElkGraphJson.g:1148:2: ( ruleJsonMember )
                    {
                    // InternalElkGraphJson.g:1148:2: ( ruleJsonMember )
                    // InternalElkGraphJson.g:1149:3: ruleJsonMember
                    {
                     before(grammarAccess.getLabelElementAccess().getJsonMemberParserRuleCall_5()); 
                    pushFollow(FOLLOW_2);
                    ruleJsonMember();

                    state._fsp--;

                     after(grammarAccess.getLabelElementAccess().getJsonMemberParserRuleCall_5()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Alternatives"


    // $ANTLR start "rule__EdgeElement__Alternatives"
    // InternalElkGraphJson.g:1158:1: rule__EdgeElement__Alternatives : ( ( ruleElkId ) | ( ( rule__EdgeElement__Group_1__0 ) ) | ( ( rule__EdgeElement__Group_2__0 ) ) | ( ( rule__EdgeElement__Group_3__0 ) ) | ( ( rule__EdgeElement__Group_4__0 ) ) | ( ruleJsonMember ) );
    public final void rule__EdgeElement__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1162:1: ( ( ruleElkId ) | ( ( rule__EdgeElement__Group_1__0 ) ) | ( ( rule__EdgeElement__Group_2__0 ) ) | ( ( rule__EdgeElement__Group_3__0 ) ) | ( ( rule__EdgeElement__Group_4__0 ) ) | ( ruleJsonMember ) )
            int alt4=6;
            switch ( input.LA(1) ) {
            case 34:
            case 35:
            case 36:
                {
                alt4=1;
                }
                break;
            case 49:
            case 50:
            case 51:
                {
                alt4=2;
                }
                break;
            case 52:
            case 53:
            case 54:
                {
                alt4=3;
                }
                break;
            case 22:
            case 23:
            case 24:
                {
                alt4=4;
                }
                break;
            case 28:
            case 29:
            case 30:
            case 31:
            case 32:
            case 33:
                {
                alt4=5;
                }
                break;
            case RULE_STRING:
            case RULE_ID:
                {
                alt4=6;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 4, 0, input);

                throw nvae;
            }

            switch (alt4) {
                case 1 :
                    // InternalElkGraphJson.g:1163:2: ( ruleElkId )
                    {
                    // InternalElkGraphJson.g:1163:2: ( ruleElkId )
                    // InternalElkGraphJson.g:1164:3: ruleElkId
                    {
                     before(grammarAccess.getEdgeElementAccess().getElkIdParserRuleCall_0()); 
                    pushFollow(FOLLOW_2);
                    ruleElkId();

                    state._fsp--;

                     after(grammarAccess.getEdgeElementAccess().getElkIdParserRuleCall_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1169:2: ( ( rule__EdgeElement__Group_1__0 ) )
                    {
                    // InternalElkGraphJson.g:1169:2: ( ( rule__EdgeElement__Group_1__0 ) )
                    // InternalElkGraphJson.g:1170:3: ( rule__EdgeElement__Group_1__0 )
                    {
                     before(grammarAccess.getEdgeElementAccess().getGroup_1()); 
                    // InternalElkGraphJson.g:1171:3: ( rule__EdgeElement__Group_1__0 )
                    // InternalElkGraphJson.g:1171:4: rule__EdgeElement__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__EdgeElement__Group_1__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getEdgeElementAccess().getGroup_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1175:2: ( ( rule__EdgeElement__Group_2__0 ) )
                    {
                    // InternalElkGraphJson.g:1175:2: ( ( rule__EdgeElement__Group_2__0 ) )
                    // InternalElkGraphJson.g:1176:3: ( rule__EdgeElement__Group_2__0 )
                    {
                     before(grammarAccess.getEdgeElementAccess().getGroup_2()); 
                    // InternalElkGraphJson.g:1177:3: ( rule__EdgeElement__Group_2__0 )
                    // InternalElkGraphJson.g:1177:4: rule__EdgeElement__Group_2__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__EdgeElement__Group_2__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getEdgeElementAccess().getGroup_2()); 

                    }


                    }
                    break;
                case 4 :
                    // InternalElkGraphJson.g:1181:2: ( ( rule__EdgeElement__Group_3__0 ) )
                    {
                    // InternalElkGraphJson.g:1181:2: ( ( rule__EdgeElement__Group_3__0 ) )
                    // InternalElkGraphJson.g:1182:3: ( rule__EdgeElement__Group_3__0 )
                    {
                     before(grammarAccess.getEdgeElementAccess().getGroup_3()); 
                    // InternalElkGraphJson.g:1183:3: ( rule__EdgeElement__Group_3__0 )
                    // InternalElkGraphJson.g:1183:4: rule__EdgeElement__Group_3__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__EdgeElement__Group_3__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getEdgeElementAccess().getGroup_3()); 

                    }


                    }
                    break;
                case 5 :
                    // InternalElkGraphJson.g:1187:2: ( ( rule__EdgeElement__Group_4__0 ) )
                    {
                    // InternalElkGraphJson.g:1187:2: ( ( rule__EdgeElement__Group_4__0 ) )
                    // InternalElkGraphJson.g:1188:3: ( rule__EdgeElement__Group_4__0 )
                    {
                     before(grammarAccess.getEdgeElementAccess().getGroup_4()); 
                    // InternalElkGraphJson.g:1189:3: ( rule__EdgeElement__Group_4__0 )
                    // InternalElkGraphJson.g:1189:4: rule__EdgeElement__Group_4__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__EdgeElement__Group_4__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getEdgeElementAccess().getGroup_4()); 

                    }


                    }
                    break;
                case 6 :
                    // InternalElkGraphJson.g:1193:2: ( ruleJsonMember )
                    {
                    // InternalElkGraphJson.g:1193:2: ( ruleJsonMember )
                    // InternalElkGraphJson.g:1194:3: ruleJsonMember
                    {
                     before(grammarAccess.getEdgeElementAccess().getJsonMemberParserRuleCall_5()); 
                    pushFollow(FOLLOW_2);
                    ruleJsonMember();

                    state._fsp--;

                     after(grammarAccess.getEdgeElementAccess().getJsonMemberParserRuleCall_5()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Alternatives"


    // $ANTLR start "rule__ShapeElement__Alternatives"
    // InternalElkGraphJson.g:1203:1: rule__ShapeElement__Alternatives : ( ( ( rule__ShapeElement__Group_0__0 ) ) | ( ( rule__ShapeElement__Group_1__0 ) ) | ( ( rule__ShapeElement__Group_2__0 ) ) | ( ( rule__ShapeElement__Group_3__0 ) ) );
    public final void rule__ShapeElement__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1207:1: ( ( ( rule__ShapeElement__Group_0__0 ) ) | ( ( rule__ShapeElement__Group_1__0 ) ) | ( ( rule__ShapeElement__Group_2__0 ) ) | ( ( rule__ShapeElement__Group_3__0 ) ) )
            int alt5=4;
            switch ( input.LA(1) ) {
            case 37:
            case 38:
            case 39:
                {
                alt5=1;
                }
                break;
            case 40:
            case 41:
            case 42:
                {
                alt5=2;
                }
                break;
            case 43:
            case 44:
            case 45:
                {
                alt5=3;
                }
                break;
            case 46:
            case 47:
            case 48:
                {
                alt5=4;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 5, 0, input);

                throw nvae;
            }

            switch (alt5) {
                case 1 :
                    // InternalElkGraphJson.g:1208:2: ( ( rule__ShapeElement__Group_0__0 ) )
                    {
                    // InternalElkGraphJson.g:1208:2: ( ( rule__ShapeElement__Group_0__0 ) )
                    // InternalElkGraphJson.g:1209:3: ( rule__ShapeElement__Group_0__0 )
                    {
                     before(grammarAccess.getShapeElementAccess().getGroup_0()); 
                    // InternalElkGraphJson.g:1210:3: ( rule__ShapeElement__Group_0__0 )
                    // InternalElkGraphJson.g:1210:4: rule__ShapeElement__Group_0__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ShapeElement__Group_0__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getShapeElementAccess().getGroup_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1214:2: ( ( rule__ShapeElement__Group_1__0 ) )
                    {
                    // InternalElkGraphJson.g:1214:2: ( ( rule__ShapeElement__Group_1__0 ) )
                    // InternalElkGraphJson.g:1215:3: ( rule__ShapeElement__Group_1__0 )
                    {
                     before(grammarAccess.getShapeElementAccess().getGroup_1()); 
                    // InternalElkGraphJson.g:1216:3: ( rule__ShapeElement__Group_1__0 )
                    // InternalElkGraphJson.g:1216:4: rule__ShapeElement__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ShapeElement__Group_1__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getShapeElementAccess().getGroup_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1220:2: ( ( rule__ShapeElement__Group_2__0 ) )
                    {
                    // InternalElkGraphJson.g:1220:2: ( ( rule__ShapeElement__Group_2__0 ) )
                    // InternalElkGraphJson.g:1221:3: ( rule__ShapeElement__Group_2__0 )
                    {
                     before(grammarAccess.getShapeElementAccess().getGroup_2()); 
                    // InternalElkGraphJson.g:1222:3: ( rule__ShapeElement__Group_2__0 )
                    // InternalElkGraphJson.g:1222:4: rule__ShapeElement__Group_2__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ShapeElement__Group_2__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getShapeElementAccess().getGroup_2()); 

                    }


                    }
                    break;
                case 4 :
                    // InternalElkGraphJson.g:1226:2: ( ( rule__ShapeElement__Group_3__0 ) )
                    {
                    // InternalElkGraphJson.g:1226:2: ( ( rule__ShapeElement__Group_3__0 ) )
                    // InternalElkGraphJson.g:1227:3: ( rule__ShapeElement__Group_3__0 )
                    {
                     before(grammarAccess.getShapeElementAccess().getGroup_3()); 
                    // InternalElkGraphJson.g:1228:3: ( rule__ShapeElement__Group_3__0 )
                    // InternalElkGraphJson.g:1228:4: rule__ShapeElement__Group_3__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ShapeElement__Group_3__0();

                    state._fsp--;


                    }

                     after(grammarAccess.getShapeElementAccess().getGroup_3()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Alternatives"


    // $ANTLR start "rule__Property__Alternatives_2"
    // InternalElkGraphJson.g:1236:1: rule__Property__Alternatives_2 : ( ( ( rule__Property__ValueAssignment_2_0 ) ) | ( ( rule__Property__ValueAssignment_2_1 ) ) | ( ( rule__Property__ValueAssignment_2_2 ) ) | ( ( rule__Property__ValueAssignment_2_3 ) ) );
    public final void rule__Property__Alternatives_2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1240:1: ( ( ( rule__Property__ValueAssignment_2_0 ) ) | ( ( rule__Property__ValueAssignment_2_1 ) ) | ( ( rule__Property__ValueAssignment_2_2 ) ) | ( ( rule__Property__ValueAssignment_2_3 ) ) )
            int alt6=4;
            switch ( input.LA(1) ) {
            case RULE_STRING:
                {
                alt6=1;
                }
                break;
            case RULE_SIGNED_INT:
            case RULE_FLOAT:
                {
                alt6=2;
                }
                break;
            case 13:
            case 14:
                {
                alt6=3;
                }
                break;
            case 62:
                {
                alt6=4;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 6, 0, input);

                throw nvae;
            }

            switch (alt6) {
                case 1 :
                    // InternalElkGraphJson.g:1241:2: ( ( rule__Property__ValueAssignment_2_0 ) )
                    {
                    // InternalElkGraphJson.g:1241:2: ( ( rule__Property__ValueAssignment_2_0 ) )
                    // InternalElkGraphJson.g:1242:3: ( rule__Property__ValueAssignment_2_0 )
                    {
                     before(grammarAccess.getPropertyAccess().getValueAssignment_2_0()); 
                    // InternalElkGraphJson.g:1243:3: ( rule__Property__ValueAssignment_2_0 )
                    // InternalElkGraphJson.g:1243:4: rule__Property__ValueAssignment_2_0
                    {
                    pushFollow(FOLLOW_2);
                    rule__Property__ValueAssignment_2_0();

                    state._fsp--;


                    }

                     after(grammarAccess.getPropertyAccess().getValueAssignment_2_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1247:2: ( ( rule__Property__ValueAssignment_2_1 ) )
                    {
                    // InternalElkGraphJson.g:1247:2: ( ( rule__Property__ValueAssignment_2_1 ) )
                    // InternalElkGraphJson.g:1248:3: ( rule__Property__ValueAssignment_2_1 )
                    {
                     before(grammarAccess.getPropertyAccess().getValueAssignment_2_1()); 
                    // InternalElkGraphJson.g:1249:3: ( rule__Property__ValueAssignment_2_1 )
                    // InternalElkGraphJson.g:1249:4: rule__Property__ValueAssignment_2_1
                    {
                    pushFollow(FOLLOW_2);
                    rule__Property__ValueAssignment_2_1();

                    state._fsp--;


                    }

                     after(grammarAccess.getPropertyAccess().getValueAssignment_2_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1253:2: ( ( rule__Property__ValueAssignment_2_2 ) )
                    {
                    // InternalElkGraphJson.g:1253:2: ( ( rule__Property__ValueAssignment_2_2 ) )
                    // InternalElkGraphJson.g:1254:3: ( rule__Property__ValueAssignment_2_2 )
                    {
                     before(grammarAccess.getPropertyAccess().getValueAssignment_2_2()); 
                    // InternalElkGraphJson.g:1255:3: ( rule__Property__ValueAssignment_2_2 )
                    // InternalElkGraphJson.g:1255:4: rule__Property__ValueAssignment_2_2
                    {
                    pushFollow(FOLLOW_2);
                    rule__Property__ValueAssignment_2_2();

                    state._fsp--;


                    }

                     after(grammarAccess.getPropertyAccess().getValueAssignment_2_2()); 

                    }


                    }
                    break;
                case 4 :
                    // InternalElkGraphJson.g:1259:2: ( ( rule__Property__ValueAssignment_2_3 ) )
                    {
                    // InternalElkGraphJson.g:1259:2: ( ( rule__Property__ValueAssignment_2_3 ) )
                    // InternalElkGraphJson.g:1260:3: ( rule__Property__ValueAssignment_2_3 )
                    {
                     before(grammarAccess.getPropertyAccess().getValueAssignment_2_3());
                    // InternalElkGraphJson.g:1261:3: ( rule__Property__ValueAssignment_2_3 )
                    // InternalElkGraphJson.g:1261:4: rule__Property__ValueAssignment_2_3
                    {
                    pushFollow(FOLLOW_2);
                    rule__Property__ValueAssignment_2_3();

                    state._fsp--;


                    }

                     after(grammarAccess.getPropertyAccess().getValueAssignment_2_3());

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__Alternatives_2"


    // $ANTLR start "rule__PropertyKey__Alternatives"
    // InternalElkGraphJson.g:1269:1: rule__PropertyKey__Alternatives : ( ( RULE_STRING ) | ( RULE_ID ) );
    public final void rule__PropertyKey__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1273:1: ( ( RULE_STRING ) | ( RULE_ID ) )
            int alt7=2;
            int LA7_0 = input.LA(1);

            if ( (LA7_0==RULE_STRING) ) {
                alt7=1;
            }
            else if ( (LA7_0==RULE_ID) ) {
                alt7=2;
            }
            else {
                NoViableAltException nvae =
                    new NoViableAltException("", 7, 0, input);

                throw nvae;
            }
            switch (alt7) {
                case 1 :
                    // InternalElkGraphJson.g:1274:2: ( RULE_STRING )
                    {
                    // InternalElkGraphJson.g:1274:2: ( RULE_STRING )
                    // InternalElkGraphJson.g:1275:3: RULE_STRING
                    {
                     before(grammarAccess.getPropertyKeyAccess().getSTRINGTerminalRuleCall_0()); 
                    match(input,RULE_STRING,FOLLOW_2); 
                     after(grammarAccess.getPropertyKeyAccess().getSTRINGTerminalRuleCall_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1280:2: ( RULE_ID )
                    {
                    // InternalElkGraphJson.g:1280:2: ( RULE_ID )
                    // InternalElkGraphJson.g:1281:3: RULE_ID
                    {
                     before(grammarAccess.getPropertyKeyAccess().getIDTerminalRuleCall_1()); 
                    match(input,RULE_ID,FOLLOW_2); 
                     after(grammarAccess.getPropertyKeyAccess().getIDTerminalRuleCall_1()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PropertyKey__Alternatives"


    // $ANTLR start "rule__NumberValue__Alternatives"
    // InternalElkGraphJson.g:1290:1: rule__NumberValue__Alternatives : ( ( RULE_SIGNED_INT ) | ( RULE_FLOAT ) );
    public final void rule__NumberValue__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1294:1: ( ( RULE_SIGNED_INT ) | ( RULE_FLOAT ) )
            int alt8=2;
            int LA8_0 = input.LA(1);

            if ( (LA8_0==RULE_SIGNED_INT) ) {
                alt8=1;
            }
            else if ( (LA8_0==RULE_FLOAT) ) {
                alt8=2;
            }
            else {
                NoViableAltException nvae =
                    new NoViableAltException("", 8, 0, input);

                throw nvae;
            }
            switch (alt8) {
                case 1 :
                    // InternalElkGraphJson.g:1295:2: ( RULE_SIGNED_INT )
                    {
                    // InternalElkGraphJson.g:1295:2: ( RULE_SIGNED_INT )
                    // InternalElkGraphJson.g:1296:3: RULE_SIGNED_INT
                    {
                     before(grammarAccess.getNumberValueAccess().getSIGNED_INTTerminalRuleCall_0()); 
                    match(input,RULE_SIGNED_INT,FOLLOW_2); 
                     after(grammarAccess.getNumberValueAccess().getSIGNED_INTTerminalRuleCall_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1301:2: ( RULE_FLOAT )
                    {
                    // InternalElkGraphJson.g:1301:2: ( RULE_FLOAT )
                    // InternalElkGraphJson.g:1302:3: RULE_FLOAT
                    {
                     before(grammarAccess.getNumberValueAccess().getFLOATTerminalRuleCall_1()); 
                    match(input,RULE_FLOAT,FOLLOW_2); 
                     after(grammarAccess.getNumberValueAccess().getFLOATTerminalRuleCall_1()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NumberValue__Alternatives"


    // $ANTLR start "rule__BooleanValue__Alternatives"
    // InternalElkGraphJson.g:1311:1: rule__BooleanValue__Alternatives : ( ( 'true' ) | ( 'false' ) );
    public final void rule__BooleanValue__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1315:1: ( ( 'true' ) | ( 'false' ) )
            int alt9=2;
            int LA9_0 = input.LA(1);

            if ( (LA9_0==13) ) {
                alt9=1;
            }
            else if ( (LA9_0==14) ) {
                alt9=2;
            }
            else {
                NoViableAltException nvae =
                    new NoViableAltException("", 9, 0, input);

                throw nvae;
            }
            switch (alt9) {
                case 1 :
                    // InternalElkGraphJson.g:1316:2: ( 'true' )
                    {
                    // InternalElkGraphJson.g:1316:2: ( 'true' )
                    // InternalElkGraphJson.g:1317:3: 'true'
                    {
                     before(grammarAccess.getBooleanValueAccess().getTrueKeyword_0()); 
                    match(input,13,FOLLOW_2); 
                     after(grammarAccess.getBooleanValueAccess().getTrueKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1322:2: ( 'false' )
                    {
                    // InternalElkGraphJson.g:1322:2: ( 'false' )
                    // InternalElkGraphJson.g:1323:3: 'false'
                    {
                     before(grammarAccess.getBooleanValueAccess().getFalseKeyword_1()); 
                    match(input,14,FOLLOW_2); 
                     after(grammarAccess.getBooleanValueAccess().getFalseKeyword_1()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__BooleanValue__Alternatives"


    // $ANTLR start "rule__Number__Alternatives"
    // InternalElkGraphJson.g:1332:1: rule__Number__Alternatives : ( ( RULE_SIGNED_INT ) | ( RULE_FLOAT ) );
    public final void rule__Number__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1336:1: ( ( RULE_SIGNED_INT ) | ( RULE_FLOAT ) )
            int alt10=2;
            int LA10_0 = input.LA(1);

            if ( (LA10_0==RULE_SIGNED_INT) ) {
                alt10=1;
            }
            else if ( (LA10_0==RULE_FLOAT) ) {
                alt10=2;
            }
            else {
                NoViableAltException nvae =
                    new NoViableAltException("", 10, 0, input);

                throw nvae;
            }
            switch (alt10) {
                case 1 :
                    // InternalElkGraphJson.g:1337:2: ( RULE_SIGNED_INT )
                    {
                    // InternalElkGraphJson.g:1337:2: ( RULE_SIGNED_INT )
                    // InternalElkGraphJson.g:1338:3: RULE_SIGNED_INT
                    {
                     before(grammarAccess.getNumberAccess().getSIGNED_INTTerminalRuleCall_0()); 
                    match(input,RULE_SIGNED_INT,FOLLOW_2); 
                     after(grammarAccess.getNumberAccess().getSIGNED_INTTerminalRuleCall_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1343:2: ( RULE_FLOAT )
                    {
                    // InternalElkGraphJson.g:1343:2: ( RULE_FLOAT )
                    // InternalElkGraphJson.g:1344:3: RULE_FLOAT
                    {
                     before(grammarAccess.getNumberAccess().getFLOATTerminalRuleCall_1()); 
                    match(input,RULE_FLOAT,FOLLOW_2); 
                     after(grammarAccess.getNumberAccess().getFLOATTerminalRuleCall_1()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Number__Alternatives"


    // $ANTLR start "rule__JsonMember__Alternatives_0"
    // InternalElkGraphJson.g:1353:1: rule__JsonMember__Alternatives_0 : ( ( RULE_STRING ) | ( RULE_ID ) );
    public final void rule__JsonMember__Alternatives_0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1357:1: ( ( RULE_STRING ) | ( RULE_ID ) )
            int alt11=2;
            int LA11_0 = input.LA(1);

            if ( (LA11_0==RULE_STRING) ) {
                alt11=1;
            }
            else if ( (LA11_0==RULE_ID) ) {
                alt11=2;
            }
            else {
                NoViableAltException nvae =
                    new NoViableAltException("", 11, 0, input);

                throw nvae;
            }
            switch (alt11) {
                case 1 :
                    // InternalElkGraphJson.g:1358:2: ( RULE_STRING )
                    {
                    // InternalElkGraphJson.g:1358:2: ( RULE_STRING )
                    // InternalElkGraphJson.g:1359:3: RULE_STRING
                    {
                     before(grammarAccess.getJsonMemberAccess().getSTRINGTerminalRuleCall_0_0()); 
                    match(input,RULE_STRING,FOLLOW_2); 
                     after(grammarAccess.getJsonMemberAccess().getSTRINGTerminalRuleCall_0_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1364:2: ( RULE_ID )
                    {
                    // InternalElkGraphJson.g:1364:2: ( RULE_ID )
                    // InternalElkGraphJson.g:1365:3: RULE_ID
                    {
                     before(grammarAccess.getJsonMemberAccess().getIDTerminalRuleCall_0_1()); 
                    match(input,RULE_ID,FOLLOW_2); 
                     after(grammarAccess.getJsonMemberAccess().getIDTerminalRuleCall_0_1()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonMember__Alternatives_0"


    // $ANTLR start "rule__JsonValue__Alternatives"
    // InternalElkGraphJson.g:1374:1: rule__JsonValue__Alternatives : ( ( RULE_STRING ) | ( ruleNumber ) | ( ruleJsonObject ) | ( ruleJsonArray ) | ( ruleBooleanValue ) | ( 'null' ) );
    public final void rule__JsonValue__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1378:1: ( ( RULE_STRING ) | ( ruleNumber ) | ( ruleJsonObject ) | ( ruleJsonArray ) | ( ruleBooleanValue ) | ( 'null' ) )
            int alt12=6;
            switch ( input.LA(1) ) {
            case RULE_STRING:
                {
                alt12=1;
                }
                break;
            case RULE_SIGNED_INT:
            case RULE_FLOAT:
                {
                alt12=2;
                }
                break;
            case 58:
                {
                alt12=3;
                }
                break;
            case 62:
                {
                alt12=4;
                }
                break;
            case 13:
            case 14:
                {
                alt12=5;
                }
                break;
            case 15:
                {
                alt12=6;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 12, 0, input);

                throw nvae;
            }

            switch (alt12) {
                case 1 :
                    // InternalElkGraphJson.g:1379:2: ( RULE_STRING )
                    {
                    // InternalElkGraphJson.g:1379:2: ( RULE_STRING )
                    // InternalElkGraphJson.g:1380:3: RULE_STRING
                    {
                     before(grammarAccess.getJsonValueAccess().getSTRINGTerminalRuleCall_0()); 
                    match(input,RULE_STRING,FOLLOW_2); 
                     after(grammarAccess.getJsonValueAccess().getSTRINGTerminalRuleCall_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1385:2: ( ruleNumber )
                    {
                    // InternalElkGraphJson.g:1385:2: ( ruleNumber )
                    // InternalElkGraphJson.g:1386:3: ruleNumber
                    {
                     before(grammarAccess.getJsonValueAccess().getNumberParserRuleCall_1()); 
                    pushFollow(FOLLOW_2);
                    ruleNumber();

                    state._fsp--;

                     after(grammarAccess.getJsonValueAccess().getNumberParserRuleCall_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1391:2: ( ruleJsonObject )
                    {
                    // InternalElkGraphJson.g:1391:2: ( ruleJsonObject )
                    // InternalElkGraphJson.g:1392:3: ruleJsonObject
                    {
                     before(grammarAccess.getJsonValueAccess().getJsonObjectParserRuleCall_2()); 
                    pushFollow(FOLLOW_2);
                    ruleJsonObject();

                    state._fsp--;

                     after(grammarAccess.getJsonValueAccess().getJsonObjectParserRuleCall_2()); 

                    }


                    }
                    break;
                case 4 :
                    // InternalElkGraphJson.g:1397:2: ( ruleJsonArray )
                    {
                    // InternalElkGraphJson.g:1397:2: ( ruleJsonArray )
                    // InternalElkGraphJson.g:1398:3: ruleJsonArray
                    {
                     before(grammarAccess.getJsonValueAccess().getJsonArrayParserRuleCall_3()); 
                    pushFollow(FOLLOW_2);
                    ruleJsonArray();

                    state._fsp--;

                     after(grammarAccess.getJsonValueAccess().getJsonArrayParserRuleCall_3()); 

                    }


                    }
                    break;
                case 5 :
                    // InternalElkGraphJson.g:1403:2: ( ruleBooleanValue )
                    {
                    // InternalElkGraphJson.g:1403:2: ( ruleBooleanValue )
                    // InternalElkGraphJson.g:1404:3: ruleBooleanValue
                    {
                     before(grammarAccess.getJsonValueAccess().getBooleanValueParserRuleCall_4()); 
                    pushFollow(FOLLOW_2);
                    ruleBooleanValue();

                    state._fsp--;

                     after(grammarAccess.getJsonValueAccess().getBooleanValueParserRuleCall_4()); 

                    }


                    }
                    break;
                case 6 :
                    // InternalElkGraphJson.g:1409:2: ( 'null' )
                    {
                    // InternalElkGraphJson.g:1409:2: ( 'null' )
                    // InternalElkGraphJson.g:1410:3: 'null'
                    {
                     before(grammarAccess.getJsonValueAccess().getNullKeyword_5()); 
                    match(input,15,FOLLOW_2); 
                     after(grammarAccess.getJsonValueAccess().getNullKeyword_5()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonValue__Alternatives"


    // $ANTLR start "rule__KeyChildren__Alternatives"
    // InternalElkGraphJson.g:1419:1: rule__KeyChildren__Alternatives : ( ( '\"children\"' ) | ( '\\'children\\'' ) | ( 'children' ) );
    public final void rule__KeyChildren__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1423:1: ( ( '\"children\"' ) | ( '\\'children\\'' ) | ( 'children' ) )
            int alt13=3;
            switch ( input.LA(1) ) {
            case 16:
                {
                alt13=1;
                }
                break;
            case 17:
                {
                alt13=2;
                }
                break;
            case 18:
                {
                alt13=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 13, 0, input);

                throw nvae;
            }

            switch (alt13) {
                case 1 :
                    // InternalElkGraphJson.g:1424:2: ( '\"children\"' )
                    {
                    // InternalElkGraphJson.g:1424:2: ( '\"children\"' )
                    // InternalElkGraphJson.g:1425:3: '\"children\"'
                    {
                     before(grammarAccess.getKeyChildrenAccess().getChildrenKeyword_0()); 
                    match(input,16,FOLLOW_2); 
                     after(grammarAccess.getKeyChildrenAccess().getChildrenKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1430:2: ( '\\'children\\'' )
                    {
                    // InternalElkGraphJson.g:1430:2: ( '\\'children\\'' )
                    // InternalElkGraphJson.g:1431:3: '\\'children\\''
                    {
                     before(grammarAccess.getKeyChildrenAccess().getChildrenKeyword_1()); 
                    match(input,17,FOLLOW_2); 
                     after(grammarAccess.getKeyChildrenAccess().getChildrenKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1436:2: ( 'children' )
                    {
                    // InternalElkGraphJson.g:1436:2: ( 'children' )
                    // InternalElkGraphJson.g:1437:3: 'children'
                    {
                     before(grammarAccess.getKeyChildrenAccess().getChildrenKeyword_2()); 
                    match(input,18,FOLLOW_2); 
                     after(grammarAccess.getKeyChildrenAccess().getChildrenKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyChildren__Alternatives"


    // $ANTLR start "rule__KeyPorts__Alternatives"
    // InternalElkGraphJson.g:1446:1: rule__KeyPorts__Alternatives : ( ( '\"ports\"' ) | ( '\\'ports\\'' ) | ( 'ports' ) );
    public final void rule__KeyPorts__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1450:1: ( ( '\"ports\"' ) | ( '\\'ports\\'' ) | ( 'ports' ) )
            int alt14=3;
            switch ( input.LA(1) ) {
            case 19:
                {
                alt14=1;
                }
                break;
            case 20:
                {
                alt14=2;
                }
                break;
            case 21:
                {
                alt14=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 14, 0, input);

                throw nvae;
            }

            switch (alt14) {
                case 1 :
                    // InternalElkGraphJson.g:1451:2: ( '\"ports\"' )
                    {
                    // InternalElkGraphJson.g:1451:2: ( '\"ports\"' )
                    // InternalElkGraphJson.g:1452:3: '\"ports\"'
                    {
                     before(grammarAccess.getKeyPortsAccess().getPortsKeyword_0()); 
                    match(input,19,FOLLOW_2); 
                     after(grammarAccess.getKeyPortsAccess().getPortsKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1457:2: ( '\\'ports\\'' )
                    {
                    // InternalElkGraphJson.g:1457:2: ( '\\'ports\\'' )
                    // InternalElkGraphJson.g:1458:3: '\\'ports\\''
                    {
                     before(grammarAccess.getKeyPortsAccess().getPortsKeyword_1()); 
                    match(input,20,FOLLOW_2); 
                     after(grammarAccess.getKeyPortsAccess().getPortsKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1463:2: ( 'ports' )
                    {
                    // InternalElkGraphJson.g:1463:2: ( 'ports' )
                    // InternalElkGraphJson.g:1464:3: 'ports'
                    {
                     before(grammarAccess.getKeyPortsAccess().getPortsKeyword_2()); 
                    match(input,21,FOLLOW_2); 
                     after(grammarAccess.getKeyPortsAccess().getPortsKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyPorts__Alternatives"


    // $ANTLR start "rule__KeyLabels__Alternatives"
    // InternalElkGraphJson.g:1473:1: rule__KeyLabels__Alternatives : ( ( '\"labels\"' ) | ( '\\'labels\\'' ) | ( 'labels' ) );
    public final void rule__KeyLabels__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1477:1: ( ( '\"labels\"' ) | ( '\\'labels\\'' ) | ( 'labels' ) )
            int alt15=3;
            switch ( input.LA(1) ) {
            case 22:
                {
                alt15=1;
                }
                break;
            case 23:
                {
                alt15=2;
                }
                break;
            case 24:
                {
                alt15=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 15, 0, input);

                throw nvae;
            }

            switch (alt15) {
                case 1 :
                    // InternalElkGraphJson.g:1478:2: ( '\"labels\"' )
                    {
                    // InternalElkGraphJson.g:1478:2: ( '\"labels\"' )
                    // InternalElkGraphJson.g:1479:3: '\"labels\"'
                    {
                     before(grammarAccess.getKeyLabelsAccess().getLabelsKeyword_0()); 
                    match(input,22,FOLLOW_2); 
                     after(grammarAccess.getKeyLabelsAccess().getLabelsKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1484:2: ( '\\'labels\\'' )
                    {
                    // InternalElkGraphJson.g:1484:2: ( '\\'labels\\'' )
                    // InternalElkGraphJson.g:1485:3: '\\'labels\\''
                    {
                     before(grammarAccess.getKeyLabelsAccess().getLabelsKeyword_1()); 
                    match(input,23,FOLLOW_2); 
                     after(grammarAccess.getKeyLabelsAccess().getLabelsKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1490:2: ( 'labels' )
                    {
                    // InternalElkGraphJson.g:1490:2: ( 'labels' )
                    // InternalElkGraphJson.g:1491:3: 'labels'
                    {
                     before(grammarAccess.getKeyLabelsAccess().getLabelsKeyword_2()); 
                    match(input,24,FOLLOW_2); 
                     after(grammarAccess.getKeyLabelsAccess().getLabelsKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyLabels__Alternatives"


    // $ANTLR start "rule__KeyEdges__Alternatives"
    // InternalElkGraphJson.g:1500:1: rule__KeyEdges__Alternatives : ( ( '\"edges\"' ) | ( '\\'edges\\'' ) | ( 'edges' ) );
    public final void rule__KeyEdges__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1504:1: ( ( '\"edges\"' ) | ( '\\'edges\\'' ) | ( 'edges' ) )
            int alt16=3;
            switch ( input.LA(1) ) {
            case 25:
                {
                alt16=1;
                }
                break;
            case 26:
                {
                alt16=2;
                }
                break;
            case 27:
                {
                alt16=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 16, 0, input);

                throw nvae;
            }

            switch (alt16) {
                case 1 :
                    // InternalElkGraphJson.g:1505:2: ( '\"edges\"' )
                    {
                    // InternalElkGraphJson.g:1505:2: ( '\"edges\"' )
                    // InternalElkGraphJson.g:1506:3: '\"edges\"'
                    {
                     before(grammarAccess.getKeyEdgesAccess().getEdgesKeyword_0()); 
                    match(input,25,FOLLOW_2); 
                     after(grammarAccess.getKeyEdgesAccess().getEdgesKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1511:2: ( '\\'edges\\'' )
                    {
                    // InternalElkGraphJson.g:1511:2: ( '\\'edges\\'' )
                    // InternalElkGraphJson.g:1512:3: '\\'edges\\''
                    {
                     before(grammarAccess.getKeyEdgesAccess().getEdgesKeyword_1()); 
                    match(input,26,FOLLOW_2); 
                     after(grammarAccess.getKeyEdgesAccess().getEdgesKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1517:2: ( 'edges' )
                    {
                    // InternalElkGraphJson.g:1517:2: ( 'edges' )
                    // InternalElkGraphJson.g:1518:3: 'edges'
                    {
                     before(grammarAccess.getKeyEdgesAccess().getEdgesKeyword_2()); 
                    match(input,27,FOLLOW_2); 
                     after(grammarAccess.getKeyEdgesAccess().getEdgesKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyEdges__Alternatives"


    // $ANTLR start "rule__KeyLayoutOptions__Alternatives"
    // InternalElkGraphJson.g:1527:1: rule__KeyLayoutOptions__Alternatives : ( ( '\"layoutOptions\"' ) | ( '\\'layoutOptions\\'' ) | ( 'layoutOptions' ) | ( '\"properties\"' ) | ( '\\'properties\\'' ) | ( 'properties' ) );
    public final void rule__KeyLayoutOptions__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1531:1: ( ( '\"layoutOptions\"' ) | ( '\\'layoutOptions\\'' ) | ( 'layoutOptions' ) | ( '\"properties\"' ) | ( '\\'properties\\'' ) | ( 'properties' ) )
            int alt17=6;
            switch ( input.LA(1) ) {
            case 28:
                {
                alt17=1;
                }
                break;
            case 29:
                {
                alt17=2;
                }
                break;
            case 30:
                {
                alt17=3;
                }
                break;
            case 31:
                {
                alt17=4;
                }
                break;
            case 32:
                {
                alt17=5;
                }
                break;
            case 33:
                {
                alt17=6;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 17, 0, input);

                throw nvae;
            }

            switch (alt17) {
                case 1 :
                    // InternalElkGraphJson.g:1532:2: ( '\"layoutOptions\"' )
                    {
                    // InternalElkGraphJson.g:1532:2: ( '\"layoutOptions\"' )
                    // InternalElkGraphJson.g:1533:3: '\"layoutOptions\"'
                    {
                     before(grammarAccess.getKeyLayoutOptionsAccess().getLayoutOptionsKeyword_0()); 
                    match(input,28,FOLLOW_2); 
                     after(grammarAccess.getKeyLayoutOptionsAccess().getLayoutOptionsKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1538:2: ( '\\'layoutOptions\\'' )
                    {
                    // InternalElkGraphJson.g:1538:2: ( '\\'layoutOptions\\'' )
                    // InternalElkGraphJson.g:1539:3: '\\'layoutOptions\\''
                    {
                     before(grammarAccess.getKeyLayoutOptionsAccess().getLayoutOptionsKeyword_1()); 
                    match(input,29,FOLLOW_2); 
                     after(grammarAccess.getKeyLayoutOptionsAccess().getLayoutOptionsKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1544:2: ( 'layoutOptions' )
                    {
                    // InternalElkGraphJson.g:1544:2: ( 'layoutOptions' )
                    // InternalElkGraphJson.g:1545:3: 'layoutOptions'
                    {
                     before(grammarAccess.getKeyLayoutOptionsAccess().getLayoutOptionsKeyword_2()); 
                    match(input,30,FOLLOW_2); 
                     after(grammarAccess.getKeyLayoutOptionsAccess().getLayoutOptionsKeyword_2()); 

                    }


                    }
                    break;
                case 4 :
                    // InternalElkGraphJson.g:1550:2: ( '\"properties\"' )
                    {
                    // InternalElkGraphJson.g:1550:2: ( '\"properties\"' )
                    // InternalElkGraphJson.g:1551:3: '\"properties\"'
                    {
                     before(grammarAccess.getKeyLayoutOptionsAccess().getPropertiesKeyword_3()); 
                    match(input,31,FOLLOW_2); 
                     after(grammarAccess.getKeyLayoutOptionsAccess().getPropertiesKeyword_3()); 

                    }


                    }
                    break;
                case 5 :
                    // InternalElkGraphJson.g:1556:2: ( '\\'properties\\'' )
                    {
                    // InternalElkGraphJson.g:1556:2: ( '\\'properties\\'' )
                    // InternalElkGraphJson.g:1557:3: '\\'properties\\''
                    {
                     before(grammarAccess.getKeyLayoutOptionsAccess().getPropertiesKeyword_4()); 
                    match(input,32,FOLLOW_2); 
                     after(grammarAccess.getKeyLayoutOptionsAccess().getPropertiesKeyword_4()); 

                    }


                    }
                    break;
                case 6 :
                    // InternalElkGraphJson.g:1562:2: ( 'properties' )
                    {
                    // InternalElkGraphJson.g:1562:2: ( 'properties' )
                    // InternalElkGraphJson.g:1563:3: 'properties'
                    {
                     before(grammarAccess.getKeyLayoutOptionsAccess().getPropertiesKeyword_5()); 
                    match(input,33,FOLLOW_2); 
                     after(grammarAccess.getKeyLayoutOptionsAccess().getPropertiesKeyword_5()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyLayoutOptions__Alternatives"


    // $ANTLR start "rule__KeyId__Alternatives"
    // InternalElkGraphJson.g:1572:1: rule__KeyId__Alternatives : ( ( '\"id\"' ) | ( '\\'id\\'' ) | ( 'id' ) );
    public final void rule__KeyId__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1576:1: ( ( '\"id\"' ) | ( '\\'id\\'' ) | ( 'id' ) )
            int alt18=3;
            switch ( input.LA(1) ) {
            case 34:
                {
                alt18=1;
                }
                break;
            case 35:
                {
                alt18=2;
                }
                break;
            case 36:
                {
                alt18=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 18, 0, input);

                throw nvae;
            }

            switch (alt18) {
                case 1 :
                    // InternalElkGraphJson.g:1577:2: ( '\"id\"' )
                    {
                    // InternalElkGraphJson.g:1577:2: ( '\"id\"' )
                    // InternalElkGraphJson.g:1578:3: '\"id\"'
                    {
                     before(grammarAccess.getKeyIdAccess().getIdKeyword_0()); 
                    match(input,34,FOLLOW_2); 
                     after(grammarAccess.getKeyIdAccess().getIdKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1583:2: ( '\\'id\\'' )
                    {
                    // InternalElkGraphJson.g:1583:2: ( '\\'id\\'' )
                    // InternalElkGraphJson.g:1584:3: '\\'id\\''
                    {
                     before(grammarAccess.getKeyIdAccess().getIdKeyword_1()); 
                    match(input,35,FOLLOW_2); 
                     after(grammarAccess.getKeyIdAccess().getIdKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1589:2: ( 'id' )
                    {
                    // InternalElkGraphJson.g:1589:2: ( 'id' )
                    // InternalElkGraphJson.g:1590:3: 'id'
                    {
                     before(grammarAccess.getKeyIdAccess().getIdKeyword_2()); 
                    match(input,36,FOLLOW_2); 
                     after(grammarAccess.getKeyIdAccess().getIdKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyId__Alternatives"


    // $ANTLR start "rule__KeyX__Alternatives"
    // InternalElkGraphJson.g:1599:1: rule__KeyX__Alternatives : ( ( '\"x\"' ) | ( '\\'x\\'' ) | ( 'x' ) );
    public final void rule__KeyX__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1603:1: ( ( '\"x\"' ) | ( '\\'x\\'' ) | ( 'x' ) )
            int alt19=3;
            switch ( input.LA(1) ) {
            case 37:
                {
                alt19=1;
                }
                break;
            case 38:
                {
                alt19=2;
                }
                break;
            case 39:
                {
                alt19=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 19, 0, input);

                throw nvae;
            }

            switch (alt19) {
                case 1 :
                    // InternalElkGraphJson.g:1604:2: ( '\"x\"' )
                    {
                    // InternalElkGraphJson.g:1604:2: ( '\"x\"' )
                    // InternalElkGraphJson.g:1605:3: '\"x\"'
                    {
                     before(grammarAccess.getKeyXAccess().getXKeyword_0()); 
                    match(input,37,FOLLOW_2); 
                     after(grammarAccess.getKeyXAccess().getXKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1610:2: ( '\\'x\\'' )
                    {
                    // InternalElkGraphJson.g:1610:2: ( '\\'x\\'' )
                    // InternalElkGraphJson.g:1611:3: '\\'x\\''
                    {
                     before(grammarAccess.getKeyXAccess().getXKeyword_1()); 
                    match(input,38,FOLLOW_2); 
                     after(grammarAccess.getKeyXAccess().getXKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1616:2: ( 'x' )
                    {
                    // InternalElkGraphJson.g:1616:2: ( 'x' )
                    // InternalElkGraphJson.g:1617:3: 'x'
                    {
                     before(grammarAccess.getKeyXAccess().getXKeyword_2()); 
                    match(input,39,FOLLOW_2); 
                     after(grammarAccess.getKeyXAccess().getXKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyX__Alternatives"


    // $ANTLR start "rule__KeyY__Alternatives"
    // InternalElkGraphJson.g:1626:1: rule__KeyY__Alternatives : ( ( '\"y\"' ) | ( '\\'y\\'' ) | ( 'y' ) );
    public final void rule__KeyY__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1630:1: ( ( '\"y\"' ) | ( '\\'y\\'' ) | ( 'y' ) )
            int alt20=3;
            switch ( input.LA(1) ) {
            case 40:
                {
                alt20=1;
                }
                break;
            case 41:
                {
                alt20=2;
                }
                break;
            case 42:
                {
                alt20=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 20, 0, input);

                throw nvae;
            }

            switch (alt20) {
                case 1 :
                    // InternalElkGraphJson.g:1631:2: ( '\"y\"' )
                    {
                    // InternalElkGraphJson.g:1631:2: ( '\"y\"' )
                    // InternalElkGraphJson.g:1632:3: '\"y\"'
                    {
                     before(grammarAccess.getKeyYAccess().getYKeyword_0()); 
                    match(input,40,FOLLOW_2); 
                     after(grammarAccess.getKeyYAccess().getYKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1637:2: ( '\\'y\\'' )
                    {
                    // InternalElkGraphJson.g:1637:2: ( '\\'y\\'' )
                    // InternalElkGraphJson.g:1638:3: '\\'y\\''
                    {
                     before(grammarAccess.getKeyYAccess().getYKeyword_1()); 
                    match(input,41,FOLLOW_2); 
                     after(grammarAccess.getKeyYAccess().getYKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1643:2: ( 'y' )
                    {
                    // InternalElkGraphJson.g:1643:2: ( 'y' )
                    // InternalElkGraphJson.g:1644:3: 'y'
                    {
                     before(grammarAccess.getKeyYAccess().getYKeyword_2()); 
                    match(input,42,FOLLOW_2); 
                     after(grammarAccess.getKeyYAccess().getYKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyY__Alternatives"


    // $ANTLR start "rule__KeyWidth__Alternatives"
    // InternalElkGraphJson.g:1653:1: rule__KeyWidth__Alternatives : ( ( '\"width\"' ) | ( '\\'width\\'' ) | ( 'width' ) );
    public final void rule__KeyWidth__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1657:1: ( ( '\"width\"' ) | ( '\\'width\\'' ) | ( 'width' ) )
            int alt21=3;
            switch ( input.LA(1) ) {
            case 43:
                {
                alt21=1;
                }
                break;
            case 44:
                {
                alt21=2;
                }
                break;
            case 45:
                {
                alt21=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 21, 0, input);

                throw nvae;
            }

            switch (alt21) {
                case 1 :
                    // InternalElkGraphJson.g:1658:2: ( '\"width\"' )
                    {
                    // InternalElkGraphJson.g:1658:2: ( '\"width\"' )
                    // InternalElkGraphJson.g:1659:3: '\"width\"'
                    {
                     before(grammarAccess.getKeyWidthAccess().getWidthKeyword_0()); 
                    match(input,43,FOLLOW_2); 
                     after(grammarAccess.getKeyWidthAccess().getWidthKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1664:2: ( '\\'width\\'' )
                    {
                    // InternalElkGraphJson.g:1664:2: ( '\\'width\\'' )
                    // InternalElkGraphJson.g:1665:3: '\\'width\\''
                    {
                     before(grammarAccess.getKeyWidthAccess().getWidthKeyword_1()); 
                    match(input,44,FOLLOW_2); 
                     after(grammarAccess.getKeyWidthAccess().getWidthKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1670:2: ( 'width' )
                    {
                    // InternalElkGraphJson.g:1670:2: ( 'width' )
                    // InternalElkGraphJson.g:1671:3: 'width'
                    {
                     before(grammarAccess.getKeyWidthAccess().getWidthKeyword_2()); 
                    match(input,45,FOLLOW_2); 
                     after(grammarAccess.getKeyWidthAccess().getWidthKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyWidth__Alternatives"


    // $ANTLR start "rule__KeyHeight__Alternatives"
    // InternalElkGraphJson.g:1680:1: rule__KeyHeight__Alternatives : ( ( '\"height\"' ) | ( '\\'height\\'' ) | ( 'height' ) );
    public final void rule__KeyHeight__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1684:1: ( ( '\"height\"' ) | ( '\\'height\\'' ) | ( 'height' ) )
            int alt22=3;
            switch ( input.LA(1) ) {
            case 46:
                {
                alt22=1;
                }
                break;
            case 47:
                {
                alt22=2;
                }
                break;
            case 48:
                {
                alt22=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 22, 0, input);

                throw nvae;
            }

            switch (alt22) {
                case 1 :
                    // InternalElkGraphJson.g:1685:2: ( '\"height\"' )
                    {
                    // InternalElkGraphJson.g:1685:2: ( '\"height\"' )
                    // InternalElkGraphJson.g:1686:3: '\"height\"'
                    {
                     before(grammarAccess.getKeyHeightAccess().getHeightKeyword_0()); 
                    match(input,46,FOLLOW_2); 
                     after(grammarAccess.getKeyHeightAccess().getHeightKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1691:2: ( '\\'height\\'' )
                    {
                    // InternalElkGraphJson.g:1691:2: ( '\\'height\\'' )
                    // InternalElkGraphJson.g:1692:3: '\\'height\\''
                    {
                     before(grammarAccess.getKeyHeightAccess().getHeightKeyword_1()); 
                    match(input,47,FOLLOW_2); 
                     after(grammarAccess.getKeyHeightAccess().getHeightKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1697:2: ( 'height' )
                    {
                    // InternalElkGraphJson.g:1697:2: ( 'height' )
                    // InternalElkGraphJson.g:1698:3: 'height'
                    {
                     before(grammarAccess.getKeyHeightAccess().getHeightKeyword_2()); 
                    match(input,48,FOLLOW_2); 
                     after(grammarAccess.getKeyHeightAccess().getHeightKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyHeight__Alternatives"


    // $ANTLR start "rule__KeySources__Alternatives"
    // InternalElkGraphJson.g:1707:1: rule__KeySources__Alternatives : ( ( '\"sources\"' ) | ( '\\'sources\\'' ) | ( 'sources' ) );
    public final void rule__KeySources__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1711:1: ( ( '\"sources\"' ) | ( '\\'sources\\'' ) | ( 'sources' ) )
            int alt23=3;
            switch ( input.LA(1) ) {
            case 49:
                {
                alt23=1;
                }
                break;
            case 50:
                {
                alt23=2;
                }
                break;
            case 51:
                {
                alt23=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 23, 0, input);

                throw nvae;
            }

            switch (alt23) {
                case 1 :
                    // InternalElkGraphJson.g:1712:2: ( '\"sources\"' )
                    {
                    // InternalElkGraphJson.g:1712:2: ( '\"sources\"' )
                    // InternalElkGraphJson.g:1713:3: '\"sources\"'
                    {
                     before(grammarAccess.getKeySourcesAccess().getSourcesKeyword_0()); 
                    match(input,49,FOLLOW_2); 
                     after(grammarAccess.getKeySourcesAccess().getSourcesKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1718:2: ( '\\'sources\\'' )
                    {
                    // InternalElkGraphJson.g:1718:2: ( '\\'sources\\'' )
                    // InternalElkGraphJson.g:1719:3: '\\'sources\\''
                    {
                     before(grammarAccess.getKeySourcesAccess().getSourcesKeyword_1()); 
                    match(input,50,FOLLOW_2); 
                     after(grammarAccess.getKeySourcesAccess().getSourcesKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1724:2: ( 'sources' )
                    {
                    // InternalElkGraphJson.g:1724:2: ( 'sources' )
                    // InternalElkGraphJson.g:1725:3: 'sources'
                    {
                     before(grammarAccess.getKeySourcesAccess().getSourcesKeyword_2()); 
                    match(input,51,FOLLOW_2); 
                     after(grammarAccess.getKeySourcesAccess().getSourcesKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeySources__Alternatives"


    // $ANTLR start "rule__KeyTargets__Alternatives"
    // InternalElkGraphJson.g:1734:1: rule__KeyTargets__Alternatives : ( ( '\"targets\"' ) | ( '\\'targets\\'' ) | ( 'targets' ) );
    public final void rule__KeyTargets__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1738:1: ( ( '\"targets\"' ) | ( '\\'targets\\'' ) | ( 'targets' ) )
            int alt24=3;
            switch ( input.LA(1) ) {
            case 52:
                {
                alt24=1;
                }
                break;
            case 53:
                {
                alt24=2;
                }
                break;
            case 54:
                {
                alt24=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 24, 0, input);

                throw nvae;
            }

            switch (alt24) {
                case 1 :
                    // InternalElkGraphJson.g:1739:2: ( '\"targets\"' )
                    {
                    // InternalElkGraphJson.g:1739:2: ( '\"targets\"' )
                    // InternalElkGraphJson.g:1740:3: '\"targets\"'
                    {
                     before(grammarAccess.getKeyTargetsAccess().getTargetsKeyword_0()); 
                    match(input,52,FOLLOW_2); 
                     after(grammarAccess.getKeyTargetsAccess().getTargetsKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1745:2: ( '\\'targets\\'' )
                    {
                    // InternalElkGraphJson.g:1745:2: ( '\\'targets\\'' )
                    // InternalElkGraphJson.g:1746:3: '\\'targets\\''
                    {
                     before(grammarAccess.getKeyTargetsAccess().getTargetsKeyword_1()); 
                    match(input,53,FOLLOW_2); 
                     after(grammarAccess.getKeyTargetsAccess().getTargetsKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1751:2: ( 'targets' )
                    {
                    // InternalElkGraphJson.g:1751:2: ( 'targets' )
                    // InternalElkGraphJson.g:1752:3: 'targets'
                    {
                     before(grammarAccess.getKeyTargetsAccess().getTargetsKeyword_2()); 
                    match(input,54,FOLLOW_2); 
                     after(grammarAccess.getKeyTargetsAccess().getTargetsKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyTargets__Alternatives"


    // $ANTLR start "rule__KeyText__Alternatives"
    // InternalElkGraphJson.g:1761:1: rule__KeyText__Alternatives : ( ( '\"text\"' ) | ( '\\'text\\'' ) | ( 'text' ) );
    public final void rule__KeyText__Alternatives() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1765:1: ( ( '\"text\"' ) | ( '\\'text\\'' ) | ( 'text' ) )
            int alt25=3;
            switch ( input.LA(1) ) {
            case 55:
                {
                alt25=1;
                }
                break;
            case 56:
                {
                alt25=2;
                }
                break;
            case 57:
                {
                alt25=3;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 25, 0, input);

                throw nvae;
            }

            switch (alt25) {
                case 1 :
                    // InternalElkGraphJson.g:1766:2: ( '\"text\"' )
                    {
                    // InternalElkGraphJson.g:1766:2: ( '\"text\"' )
                    // InternalElkGraphJson.g:1767:3: '\"text\"'
                    {
                     before(grammarAccess.getKeyTextAccess().getTextKeyword_0()); 
                    match(input,55,FOLLOW_2); 
                     after(grammarAccess.getKeyTextAccess().getTextKeyword_0()); 

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1772:2: ( '\\'text\\'' )
                    {
                    // InternalElkGraphJson.g:1772:2: ( '\\'text\\'' )
                    // InternalElkGraphJson.g:1773:3: '\\'text\\''
                    {
                     before(grammarAccess.getKeyTextAccess().getTextKeyword_1()); 
                    match(input,56,FOLLOW_2); 
                     after(grammarAccess.getKeyTextAccess().getTextKeyword_1()); 

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1778:2: ( 'text' )
                    {
                    // InternalElkGraphJson.g:1778:2: ( 'text' )
                    // InternalElkGraphJson.g:1779:3: 'text'
                    {
                     before(grammarAccess.getKeyTextAccess().getTextKeyword_2()); 
                    match(input,57,FOLLOW_2); 
                     after(grammarAccess.getKeyTextAccess().getTextKeyword_2()); 

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__KeyText__Alternatives"


    // $ANTLR start "rule__ListElement__Alternatives"
    // InternalElkGraphJson.g:1788:1: rule__ListElement__Alternatives : ( ( RULE_SIGNED_INT ) | ( RULE_FLOAT ) | ( RULE_STRING ) | ( 'true' ) | ( 'false' ) | ( 'null' ) );
    public final void rule__ListElement__Alternatives() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:1792:1: ( ( RULE_SIGNED_INT ) | ( RULE_FLOAT ) | ( RULE_STRING ) | ( 'true' ) | ( 'false' ) | ( 'null' ) )
            int alt26=6;
            switch ( input.LA(1) ) {
            case RULE_SIGNED_INT:
                {
                alt26=1;
                }
                break;
            case RULE_FLOAT:
                {
                alt26=2;
                }
                break;
            case RULE_STRING:
                {
                alt26=3;
                }
                break;
            case 13:
                {
                alt26=4;
                }
                break;
            case 14:
                {
                alt26=5;
                }
                break;
            case 15:
                {
                alt26=6;
                }
                break;
            default:
                NoViableAltException nvae =
                    new NoViableAltException("", 26, 0, input);

                throw nvae;
            }

            switch (alt26) {
                case 1 :
                    // InternalElkGraphJson.g:1793:2: ( RULE_SIGNED_INT )
                    {
                    // InternalElkGraphJson.g:1793:2: ( RULE_SIGNED_INT )
                    // InternalElkGraphJson.g:1794:3: RULE_SIGNED_INT
                    {
                     before(grammarAccess.getListElementAccess().getSIGNED_INTTerminalRuleCall_0());
                    match(input,RULE_SIGNED_INT,FOLLOW_2);
                     after(grammarAccess.getListElementAccess().getSIGNED_INTTerminalRuleCall_0());

                    }


                    }
                    break;
                case 2 :
                    // InternalElkGraphJson.g:1799:2: ( RULE_FLOAT )
                    {
                    // InternalElkGraphJson.g:1799:2: ( RULE_FLOAT )
                    // InternalElkGraphJson.g:1800:3: RULE_FLOAT
                    {
                     before(grammarAccess.getListElementAccess().getFLOATTerminalRuleCall_1());
                    match(input,RULE_FLOAT,FOLLOW_2);
                     after(grammarAccess.getListElementAccess().getFLOATTerminalRuleCall_1());

                    }


                    }
                    break;
                case 3 :
                    // InternalElkGraphJson.g:1805:2: ( RULE_STRING )
                    {
                    // InternalElkGraphJson.g:1805:2: ( RULE_STRING )
                    // InternalElkGraphJson.g:1806:3: RULE_STRING
                    {
                     before(grammarAccess.getListElementAccess().getSTRINGTerminalRuleCall_2());
                    match(input,RULE_STRING,FOLLOW_2);
                     after(grammarAccess.getListElementAccess().getSTRINGTerminalRuleCall_2());

                    }


                    }
                    break;
                case 4 :
                    // InternalElkGraphJson.g:1811:2: ( 'true' )
                    {
                    // InternalElkGraphJson.g:1811:2: ( 'true' )
                    // InternalElkGraphJson.g:1812:3: 'true'
                    {
                     before(grammarAccess.getListElementAccess().getTrueKeyword_3());
                    match(input,13,FOLLOW_2);
                     after(grammarAccess.getListElementAccess().getTrueKeyword_3());

                    }


                    }
                    break;
                case 5 :
                    // InternalElkGraphJson.g:1817:2: ( 'false' )
                    {
                    // InternalElkGraphJson.g:1817:2: ( 'false' )
                    // InternalElkGraphJson.g:1818:3: 'false'
                    {
                     before(grammarAccess.getListElementAccess().getFalseKeyword_4());
                    match(input,14,FOLLOW_2);
                     after(grammarAccess.getListElementAccess().getFalseKeyword_4());

                    }


                    }
                    break;
                case 6 :
                    // InternalElkGraphJson.g:1823:2: ( 'null' )
                    {
                    // InternalElkGraphJson.g:1823:2: ( 'null' )
                    // InternalElkGraphJson.g:1824:3: 'null'
                    {
                     before(grammarAccess.getListElementAccess().getNullKeyword_5());
                    match(input,15,FOLLOW_2);
                     after(grammarAccess.getListElementAccess().getNullKeyword_5());

                    }


                    }
                    break;

            }
        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListElement__Alternatives"


    // $ANTLR start "rule__ElkNode__Group__0"
    // InternalElkGraphJson.g:1833:1: rule__ElkNode__Group__0 : rule__ElkNode__Group__0__Impl rule__ElkNode__Group__1 ;
    public final void rule__ElkNode__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1837:1: ( rule__ElkNode__Group__0__Impl rule__ElkNode__Group__1 )
            // InternalElkGraphJson.g:1838:2: rule__ElkNode__Group__0__Impl rule__ElkNode__Group__1
            {
            pushFollow(FOLLOW_3);
            rule__ElkNode__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNode__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group__0"


    // $ANTLR start "rule__ElkNode__Group__0__Impl"
    // InternalElkGraphJson.g:1845:1: rule__ElkNode__Group__0__Impl : ( () ) ;
    public final void rule__ElkNode__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1849:1: ( ( () ) )
            // InternalElkGraphJson.g:1850:1: ( () )
            {
            // InternalElkGraphJson.g:1850:1: ( () )
            // InternalElkGraphJson.g:1851:2: ()
            {
             before(grammarAccess.getElkNodeAccess().getElkNodeAction_0()); 
            // InternalElkGraphJson.g:1852:2: ()
            // InternalElkGraphJson.g:1852:3:
            {
            }

             after(grammarAccess.getElkNodeAccess().getElkNodeAction_0()); 

            }


            }

        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group__0__Impl"


    // $ANTLR start "rule__ElkNode__Group__1"
    // InternalElkGraphJson.g:1860:1: rule__ElkNode__Group__1 : rule__ElkNode__Group__1__Impl rule__ElkNode__Group__2 ;
    public final void rule__ElkNode__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1864:1: ( rule__ElkNode__Group__1__Impl rule__ElkNode__Group__2 )
            // InternalElkGraphJson.g:1865:2: rule__ElkNode__Group__1__Impl rule__ElkNode__Group__2
            {
            pushFollow(FOLLOW_4);
            rule__ElkNode__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNode__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group__1"


    // $ANTLR start "rule__ElkNode__Group__1__Impl"
    // InternalElkGraphJson.g:1872:1: rule__ElkNode__Group__1__Impl : ( '{' ) ;
    public final void rule__ElkNode__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1876:1: ( ( '{' ) )
            // InternalElkGraphJson.g:1877:1: ( '{' )
            {
            // InternalElkGraphJson.g:1877:1: ( '{' )
            // InternalElkGraphJson.g:1878:2: '{'
            {
             before(grammarAccess.getElkNodeAccess().getLeftCurlyBracketKeyword_1()); 
            match(input,58,FOLLOW_2); 
             after(grammarAccess.getElkNodeAccess().getLeftCurlyBracketKeyword_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group__1__Impl"


    // $ANTLR start "rule__ElkNode__Group__2"
    // InternalElkGraphJson.g:1887:1: rule__ElkNode__Group__2 : rule__ElkNode__Group__2__Impl rule__ElkNode__Group__3 ;
    public final void rule__ElkNode__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1891:1: ( rule__ElkNode__Group__2__Impl rule__ElkNode__Group__3 )
            // InternalElkGraphJson.g:1892:2: rule__ElkNode__Group__2__Impl rule__ElkNode__Group__3
            {
            pushFollow(FOLLOW_4);
            rule__ElkNode__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNode__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group__2"


    // $ANTLR start "rule__ElkNode__Group__2__Impl"
    // InternalElkGraphJson.g:1899:1: rule__ElkNode__Group__2__Impl : ( ( rule__ElkNode__Group_2__0 )? ) ;
    public final void rule__ElkNode__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1903:1: ( ( ( rule__ElkNode__Group_2__0 )? ) )
            // InternalElkGraphJson.g:1904:1: ( ( rule__ElkNode__Group_2__0 )? )
            {
            // InternalElkGraphJson.g:1904:1: ( ( rule__ElkNode__Group_2__0 )? )
            // InternalElkGraphJson.g:1905:2: ( rule__ElkNode__Group_2__0 )?
            {
             before(grammarAccess.getElkNodeAccess().getGroup_2()); 
            // InternalElkGraphJson.g:1906:2: ( rule__ElkNode__Group_2__0 )?
            int alt27=2;
            int LA27_0 = input.LA(1);

            if ( ((LA27_0>=RULE_STRING && LA27_0<=RULE_ID)||(LA27_0>=16 && LA27_0<=48)) ) {
                alt27=1;
            }
            switch (alt27) {
                case 1 :
                    // InternalElkGraphJson.g:1906:3: rule__ElkNode__Group_2__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ElkNode__Group_2__0();

                    state._fsp--;


                    }
                    break;

            }

             after(grammarAccess.getElkNodeAccess().getGroup_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group__2__Impl"


    // $ANTLR start "rule__ElkNode__Group__3"
    // InternalElkGraphJson.g:1914:1: rule__ElkNode__Group__3 : rule__ElkNode__Group__3__Impl rule__ElkNode__Group__4 ;
    public final void rule__ElkNode__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1918:1: ( rule__ElkNode__Group__3__Impl rule__ElkNode__Group__4 )
            // InternalElkGraphJson.g:1919:2: rule__ElkNode__Group__3__Impl rule__ElkNode__Group__4
            {
            pushFollow(FOLLOW_4);
            rule__ElkNode__Group__3__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNode__Group__4();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group__3"


    // $ANTLR start "rule__ElkNode__Group__3__Impl"
    // InternalElkGraphJson.g:1926:1: rule__ElkNode__Group__3__Impl : ( ( ',' )? ) ;
    public final void rule__ElkNode__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1930:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:1931:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:1931:1: ( ( ',' )? )
            // InternalElkGraphJson.g:1932:2: ( ',' )?
            {
             before(grammarAccess.getElkNodeAccess().getCommaKeyword_3()); 
            // InternalElkGraphJson.g:1933:2: ( ',' )?
            int alt28=2;
            int LA28_0 = input.LA(1);

            if ( (LA28_0==59) ) {
                alt28=1;
            }
            switch (alt28) {
                case 1 :
                    // InternalElkGraphJson.g:1933:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getElkNodeAccess().getCommaKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group__3__Impl"


    // $ANTLR start "rule__ElkNode__Group__4"
    // InternalElkGraphJson.g:1941:1: rule__ElkNode__Group__4 : rule__ElkNode__Group__4__Impl ;
    public final void rule__ElkNode__Group__4() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1945:1: ( rule__ElkNode__Group__4__Impl )
            // InternalElkGraphJson.g:1946:2: rule__ElkNode__Group__4__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNode__Group__4__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group__4"


    // $ANTLR start "rule__ElkNode__Group__4__Impl"
    // InternalElkGraphJson.g:1952:1: rule__ElkNode__Group__4__Impl : ( '}' ) ;
    public final void rule__ElkNode__Group__4__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1956:1: ( ( '}' ) )
            // InternalElkGraphJson.g:1957:1: ( '}' )
            {
            // InternalElkGraphJson.g:1957:1: ( '}' )
            // InternalElkGraphJson.g:1958:2: '}'
            {
             before(grammarAccess.getElkNodeAccess().getRightCurlyBracketKeyword_4()); 
            match(input,60,FOLLOW_2); 
             after(grammarAccess.getElkNodeAccess().getRightCurlyBracketKeyword_4()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group__4__Impl"


    // $ANTLR start "rule__ElkNode__Group_2__0"
    // InternalElkGraphJson.g:1968:1: rule__ElkNode__Group_2__0 : rule__ElkNode__Group_2__0__Impl rule__ElkNode__Group_2__1 ;
    public final void rule__ElkNode__Group_2__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1972:1: ( rule__ElkNode__Group_2__0__Impl rule__ElkNode__Group_2__1 )
            // InternalElkGraphJson.g:1973:2: rule__ElkNode__Group_2__0__Impl rule__ElkNode__Group_2__1
            {
            pushFollow(FOLLOW_5);
            rule__ElkNode__Group_2__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNode__Group_2__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group_2__0"


    // $ANTLR start "rule__ElkNode__Group_2__0__Impl"
    // InternalElkGraphJson.g:1980:1: rule__ElkNode__Group_2__0__Impl : ( ruleNodeElement ) ;
    public final void rule__ElkNode__Group_2__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1984:1: ( ( ruleNodeElement ) )
            // InternalElkGraphJson.g:1985:1: ( ruleNodeElement )
            {
            // InternalElkGraphJson.g:1985:1: ( ruleNodeElement )
            // InternalElkGraphJson.g:1986:2: ruleNodeElement
            {
             before(grammarAccess.getElkNodeAccess().getNodeElementParserRuleCall_2_0()); 
            pushFollow(FOLLOW_2);
            ruleNodeElement();

            state._fsp--;

             after(grammarAccess.getElkNodeAccess().getNodeElementParserRuleCall_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group_2__0__Impl"


    // $ANTLR start "rule__ElkNode__Group_2__1"
    // InternalElkGraphJson.g:1995:1: rule__ElkNode__Group_2__1 : rule__ElkNode__Group_2__1__Impl ;
    public final void rule__ElkNode__Group_2__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:1999:1: ( rule__ElkNode__Group_2__1__Impl )
            // InternalElkGraphJson.g:2000:2: rule__ElkNode__Group_2__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNode__Group_2__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group_2__1"


    // $ANTLR start "rule__ElkNode__Group_2__1__Impl"
    // InternalElkGraphJson.g:2006:1: rule__ElkNode__Group_2__1__Impl : ( ( rule__ElkNode__Group_2_1__0 )* ) ;
    public final void rule__ElkNode__Group_2__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2010:1: ( ( ( rule__ElkNode__Group_2_1__0 )* ) )
            // InternalElkGraphJson.g:2011:1: ( ( rule__ElkNode__Group_2_1__0 )* )
            {
            // InternalElkGraphJson.g:2011:1: ( ( rule__ElkNode__Group_2_1__0 )* )
            // InternalElkGraphJson.g:2012:2: ( rule__ElkNode__Group_2_1__0 )*
            {
             before(grammarAccess.getElkNodeAccess().getGroup_2_1()); 
            // InternalElkGraphJson.g:2013:2: ( rule__ElkNode__Group_2_1__0 )*
            loop29:
            do {
                int alt29=2;
                int LA29_0 = input.LA(1);

                if ( (LA29_0==59) ) {
                    int LA29_1 = input.LA(2);

                    if ( ((LA29_1>=RULE_STRING && LA29_1<=RULE_ID)||(LA29_1>=16 && LA29_1<=48)) ) {
                        alt29=1;
                    }


                }


                switch (alt29) {
            	case 1 :
                    // InternalElkGraphJson.g:2013:3: rule__ElkNode__Group_2_1__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__ElkNode__Group_2_1__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop29;
                }
            } while (true);

             after(grammarAccess.getElkNodeAccess().getGroup_2_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group_2__1__Impl"


    // $ANTLR start "rule__ElkNode__Group_2_1__0"
    // InternalElkGraphJson.g:2022:1: rule__ElkNode__Group_2_1__0 : rule__ElkNode__Group_2_1__0__Impl rule__ElkNode__Group_2_1__1 ;
    public final void rule__ElkNode__Group_2_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2026:1: ( rule__ElkNode__Group_2_1__0__Impl rule__ElkNode__Group_2_1__1 )
            // InternalElkGraphJson.g:2027:2: rule__ElkNode__Group_2_1__0__Impl rule__ElkNode__Group_2_1__1
            {
            pushFollow(FOLLOW_7);
            rule__ElkNode__Group_2_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNode__Group_2_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group_2_1__0"


    // $ANTLR start "rule__ElkNode__Group_2_1__0__Impl"
    // InternalElkGraphJson.g:2034:1: rule__ElkNode__Group_2_1__0__Impl : ( ',' ) ;
    public final void rule__ElkNode__Group_2_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2038:1: ( ( ',' ) )
            // InternalElkGraphJson.g:2039:1: ( ',' )
            {
            // InternalElkGraphJson.g:2039:1: ( ',' )
            // InternalElkGraphJson.g:2040:2: ','
            {
             before(grammarAccess.getElkNodeAccess().getCommaKeyword_2_1_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getElkNodeAccess().getCommaKeyword_2_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group_2_1__0__Impl"


    // $ANTLR start "rule__ElkNode__Group_2_1__1"
    // InternalElkGraphJson.g:2049:1: rule__ElkNode__Group_2_1__1 : rule__ElkNode__Group_2_1__1__Impl ;
    public final void rule__ElkNode__Group_2_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2053:1: ( rule__ElkNode__Group_2_1__1__Impl )
            // InternalElkGraphJson.g:2054:2: rule__ElkNode__Group_2_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNode__Group_2_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group_2_1__1"


    // $ANTLR start "rule__ElkNode__Group_2_1__1__Impl"
    // InternalElkGraphJson.g:2060:1: rule__ElkNode__Group_2_1__1__Impl : ( ruleNodeElement ) ;
    public final void rule__ElkNode__Group_2_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2064:1: ( ( ruleNodeElement ) )
            // InternalElkGraphJson.g:2065:1: ( ruleNodeElement )
            {
            // InternalElkGraphJson.g:2065:1: ( ruleNodeElement )
            // InternalElkGraphJson.g:2066:2: ruleNodeElement
            {
             before(grammarAccess.getElkNodeAccess().getNodeElementParserRuleCall_2_1_1()); 
            pushFollow(FOLLOW_2);
            ruleNodeElement();

            state._fsp--;

             after(grammarAccess.getElkNodeAccess().getNodeElementParserRuleCall_2_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNode__Group_2_1__1__Impl"


    // $ANTLR start "rule__NodeElement__Group_2__0"
    // InternalElkGraphJson.g:2076:1: rule__NodeElement__Group_2__0 : rule__NodeElement__Group_2__0__Impl rule__NodeElement__Group_2__1 ;
    public final void rule__NodeElement__Group_2__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2080:1: ( rule__NodeElement__Group_2__0__Impl rule__NodeElement__Group_2__1 )
            // InternalElkGraphJson.g:2081:2: rule__NodeElement__Group_2__0__Impl rule__NodeElement__Group_2__1
            {
            pushFollow(FOLLOW_8);
            rule__NodeElement__Group_2__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_2__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_2__0"


    // $ANTLR start "rule__NodeElement__Group_2__0__Impl"
    // InternalElkGraphJson.g:2088:1: rule__NodeElement__Group_2__0__Impl : ( ruleKeyChildren ) ;
    public final void rule__NodeElement__Group_2__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2092:1: ( ( ruleKeyChildren ) )
            // InternalElkGraphJson.g:2093:1: ( ruleKeyChildren )
            {
            // InternalElkGraphJson.g:2093:1: ( ruleKeyChildren )
            // InternalElkGraphJson.g:2094:2: ruleKeyChildren
            {
             before(grammarAccess.getNodeElementAccess().getKeyChildrenParserRuleCall_2_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyChildren();

            state._fsp--;

             after(grammarAccess.getNodeElementAccess().getKeyChildrenParserRuleCall_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_2__0__Impl"


    // $ANTLR start "rule__NodeElement__Group_2__1"
    // InternalElkGraphJson.g:2103:1: rule__NodeElement__Group_2__1 : rule__NodeElement__Group_2__1__Impl rule__NodeElement__Group_2__2 ;
    public final void rule__NodeElement__Group_2__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2107:1: ( rule__NodeElement__Group_2__1__Impl rule__NodeElement__Group_2__2 )
            // InternalElkGraphJson.g:2108:2: rule__NodeElement__Group_2__1__Impl rule__NodeElement__Group_2__2
            {
            pushFollow(FOLLOW_9);
            rule__NodeElement__Group_2__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_2__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_2__1"


    // $ANTLR start "rule__NodeElement__Group_2__1__Impl"
    // InternalElkGraphJson.g:2115:1: rule__NodeElement__Group_2__1__Impl : ( ':' ) ;
    public final void rule__NodeElement__Group_2__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2119:1: ( ( ':' ) )
            // InternalElkGraphJson.g:2120:1: ( ':' )
            {
            // InternalElkGraphJson.g:2120:1: ( ':' )
            // InternalElkGraphJson.g:2121:2: ':'
            {
             before(grammarAccess.getNodeElementAccess().getColonKeyword_2_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getNodeElementAccess().getColonKeyword_2_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_2__1__Impl"


    // $ANTLR start "rule__NodeElement__Group_2__2"
    // InternalElkGraphJson.g:2130:1: rule__NodeElement__Group_2__2 : rule__NodeElement__Group_2__2__Impl ;
    public final void rule__NodeElement__Group_2__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2134:1: ( rule__NodeElement__Group_2__2__Impl )
            // InternalElkGraphJson.g:2135:2: rule__NodeElement__Group_2__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_2__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_2__2"


    // $ANTLR start "rule__NodeElement__Group_2__2__Impl"
    // InternalElkGraphJson.g:2141:1: rule__NodeElement__Group_2__2__Impl : ( ruleElkNodeChildren ) ;
    public final void rule__NodeElement__Group_2__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2145:1: ( ( ruleElkNodeChildren ) )
            // InternalElkGraphJson.g:2146:1: ( ruleElkNodeChildren )
            {
            // InternalElkGraphJson.g:2146:1: ( ruleElkNodeChildren )
            // InternalElkGraphJson.g:2147:2: ruleElkNodeChildren
            {
             before(grammarAccess.getNodeElementAccess().getElkNodeChildrenParserRuleCall_2_2()); 
            pushFollow(FOLLOW_2);
            ruleElkNodeChildren();

            state._fsp--;

             after(grammarAccess.getNodeElementAccess().getElkNodeChildrenParserRuleCall_2_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_2__2__Impl"


    // $ANTLR start "rule__NodeElement__Group_3__0"
    // InternalElkGraphJson.g:2157:1: rule__NodeElement__Group_3__0 : rule__NodeElement__Group_3__0__Impl rule__NodeElement__Group_3__1 ;
    public final void rule__NodeElement__Group_3__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2161:1: ( rule__NodeElement__Group_3__0__Impl rule__NodeElement__Group_3__1 )
            // InternalElkGraphJson.g:2162:2: rule__NodeElement__Group_3__0__Impl rule__NodeElement__Group_3__1
            {
            pushFollow(FOLLOW_8);
            rule__NodeElement__Group_3__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_3__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_3__0"


    // $ANTLR start "rule__NodeElement__Group_3__0__Impl"
    // InternalElkGraphJson.g:2169:1: rule__NodeElement__Group_3__0__Impl : ( ruleKeyPorts ) ;
    public final void rule__NodeElement__Group_3__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2173:1: ( ( ruleKeyPorts ) )
            // InternalElkGraphJson.g:2174:1: ( ruleKeyPorts )
            {
            // InternalElkGraphJson.g:2174:1: ( ruleKeyPorts )
            // InternalElkGraphJson.g:2175:2: ruleKeyPorts
            {
             before(grammarAccess.getNodeElementAccess().getKeyPortsParserRuleCall_3_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyPorts();

            state._fsp--;

             after(grammarAccess.getNodeElementAccess().getKeyPortsParserRuleCall_3_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_3__0__Impl"


    // $ANTLR start "rule__NodeElement__Group_3__1"
    // InternalElkGraphJson.g:2184:1: rule__NodeElement__Group_3__1 : rule__NodeElement__Group_3__1__Impl rule__NodeElement__Group_3__2 ;
    public final void rule__NodeElement__Group_3__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2188:1: ( rule__NodeElement__Group_3__1__Impl rule__NodeElement__Group_3__2 )
            // InternalElkGraphJson.g:2189:2: rule__NodeElement__Group_3__1__Impl rule__NodeElement__Group_3__2
            {
            pushFollow(FOLLOW_9);
            rule__NodeElement__Group_3__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_3__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_3__1"


    // $ANTLR start "rule__NodeElement__Group_3__1__Impl"
    // InternalElkGraphJson.g:2196:1: rule__NodeElement__Group_3__1__Impl : ( ':' ) ;
    public final void rule__NodeElement__Group_3__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2200:1: ( ( ':' ) )
            // InternalElkGraphJson.g:2201:1: ( ':' )
            {
            // InternalElkGraphJson.g:2201:1: ( ':' )
            // InternalElkGraphJson.g:2202:2: ':'
            {
             before(grammarAccess.getNodeElementAccess().getColonKeyword_3_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getNodeElementAccess().getColonKeyword_3_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_3__1__Impl"


    // $ANTLR start "rule__NodeElement__Group_3__2"
    // InternalElkGraphJson.g:2211:1: rule__NodeElement__Group_3__2 : rule__NodeElement__Group_3__2__Impl ;
    public final void rule__NodeElement__Group_3__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2215:1: ( rule__NodeElement__Group_3__2__Impl )
            // InternalElkGraphJson.g:2216:2: rule__NodeElement__Group_3__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_3__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_3__2"


    // $ANTLR start "rule__NodeElement__Group_3__2__Impl"
    // InternalElkGraphJson.g:2222:1: rule__NodeElement__Group_3__2__Impl : ( ruleElkNodePorts ) ;
    public final void rule__NodeElement__Group_3__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2226:1: ( ( ruleElkNodePorts ) )
            // InternalElkGraphJson.g:2227:1: ( ruleElkNodePorts )
            {
            // InternalElkGraphJson.g:2227:1: ( ruleElkNodePorts )
            // InternalElkGraphJson.g:2228:2: ruleElkNodePorts
            {
             before(grammarAccess.getNodeElementAccess().getElkNodePortsParserRuleCall_3_2()); 
            pushFollow(FOLLOW_2);
            ruleElkNodePorts();

            state._fsp--;

             after(grammarAccess.getNodeElementAccess().getElkNodePortsParserRuleCall_3_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_3__2__Impl"


    // $ANTLR start "rule__NodeElement__Group_4__0"
    // InternalElkGraphJson.g:2238:1: rule__NodeElement__Group_4__0 : rule__NodeElement__Group_4__0__Impl rule__NodeElement__Group_4__1 ;
    public final void rule__NodeElement__Group_4__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2242:1: ( rule__NodeElement__Group_4__0__Impl rule__NodeElement__Group_4__1 )
            // InternalElkGraphJson.g:2243:2: rule__NodeElement__Group_4__0__Impl rule__NodeElement__Group_4__1
            {
            pushFollow(FOLLOW_8);
            rule__NodeElement__Group_4__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_4__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_4__0"


    // $ANTLR start "rule__NodeElement__Group_4__0__Impl"
    // InternalElkGraphJson.g:2250:1: rule__NodeElement__Group_4__0__Impl : ( ruleKeyLabels ) ;
    public final void rule__NodeElement__Group_4__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2254:1: ( ( ruleKeyLabels ) )
            // InternalElkGraphJson.g:2255:1: ( ruleKeyLabels )
            {
            // InternalElkGraphJson.g:2255:1: ( ruleKeyLabels )
            // InternalElkGraphJson.g:2256:2: ruleKeyLabels
            {
             before(grammarAccess.getNodeElementAccess().getKeyLabelsParserRuleCall_4_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyLabels();

            state._fsp--;

             after(grammarAccess.getNodeElementAccess().getKeyLabelsParserRuleCall_4_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_4__0__Impl"


    // $ANTLR start "rule__NodeElement__Group_4__1"
    // InternalElkGraphJson.g:2265:1: rule__NodeElement__Group_4__1 : rule__NodeElement__Group_4__1__Impl rule__NodeElement__Group_4__2 ;
    public final void rule__NodeElement__Group_4__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2269:1: ( rule__NodeElement__Group_4__1__Impl rule__NodeElement__Group_4__2 )
            // InternalElkGraphJson.g:2270:2: rule__NodeElement__Group_4__1__Impl rule__NodeElement__Group_4__2
            {
            pushFollow(FOLLOW_9);
            rule__NodeElement__Group_4__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_4__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_4__1"


    // $ANTLR start "rule__NodeElement__Group_4__1__Impl"
    // InternalElkGraphJson.g:2277:1: rule__NodeElement__Group_4__1__Impl : ( ':' ) ;
    public final void rule__NodeElement__Group_4__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2281:1: ( ( ':' ) )
            // InternalElkGraphJson.g:2282:1: ( ':' )
            {
            // InternalElkGraphJson.g:2282:1: ( ':' )
            // InternalElkGraphJson.g:2283:2: ':'
            {
             before(grammarAccess.getNodeElementAccess().getColonKeyword_4_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getNodeElementAccess().getColonKeyword_4_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_4__1__Impl"


    // $ANTLR start "rule__NodeElement__Group_4__2"
    // InternalElkGraphJson.g:2292:1: rule__NodeElement__Group_4__2 : rule__NodeElement__Group_4__2__Impl ;
    public final void rule__NodeElement__Group_4__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2296:1: ( rule__NodeElement__Group_4__2__Impl )
            // InternalElkGraphJson.g:2297:2: rule__NodeElement__Group_4__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_4__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_4__2"


    // $ANTLR start "rule__NodeElement__Group_4__2__Impl"
    // InternalElkGraphJson.g:2303:1: rule__NodeElement__Group_4__2__Impl : ( ruleElkGraphElementLabels ) ;
    public final void rule__NodeElement__Group_4__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2307:1: ( ( ruleElkGraphElementLabels ) )
            // InternalElkGraphJson.g:2308:1: ( ruleElkGraphElementLabels )
            {
            // InternalElkGraphJson.g:2308:1: ( ruleElkGraphElementLabels )
            // InternalElkGraphJson.g:2309:2: ruleElkGraphElementLabels
            {
             before(grammarAccess.getNodeElementAccess().getElkGraphElementLabelsParserRuleCall_4_2()); 
            pushFollow(FOLLOW_2);
            ruleElkGraphElementLabels();

            state._fsp--;

             after(grammarAccess.getNodeElementAccess().getElkGraphElementLabelsParserRuleCall_4_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_4__2__Impl"


    // $ANTLR start "rule__NodeElement__Group_5__0"
    // InternalElkGraphJson.g:2319:1: rule__NodeElement__Group_5__0 : rule__NodeElement__Group_5__0__Impl rule__NodeElement__Group_5__1 ;
    public final void rule__NodeElement__Group_5__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2323:1: ( rule__NodeElement__Group_5__0__Impl rule__NodeElement__Group_5__1 )
            // InternalElkGraphJson.g:2324:2: rule__NodeElement__Group_5__0__Impl rule__NodeElement__Group_5__1
            {
            pushFollow(FOLLOW_8);
            rule__NodeElement__Group_5__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_5__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_5__0"


    // $ANTLR start "rule__NodeElement__Group_5__0__Impl"
    // InternalElkGraphJson.g:2331:1: rule__NodeElement__Group_5__0__Impl : ( ruleKeyEdges ) ;
    public final void rule__NodeElement__Group_5__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2335:1: ( ( ruleKeyEdges ) )
            // InternalElkGraphJson.g:2336:1: ( ruleKeyEdges )
            {
            // InternalElkGraphJson.g:2336:1: ( ruleKeyEdges )
            // InternalElkGraphJson.g:2337:2: ruleKeyEdges
            {
             before(grammarAccess.getNodeElementAccess().getKeyEdgesParserRuleCall_5_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyEdges();

            state._fsp--;

             after(grammarAccess.getNodeElementAccess().getKeyEdgesParserRuleCall_5_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_5__0__Impl"


    // $ANTLR start "rule__NodeElement__Group_5__1"
    // InternalElkGraphJson.g:2346:1: rule__NodeElement__Group_5__1 : rule__NodeElement__Group_5__1__Impl rule__NodeElement__Group_5__2 ;
    public final void rule__NodeElement__Group_5__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2350:1: ( rule__NodeElement__Group_5__1__Impl rule__NodeElement__Group_5__2 )
            // InternalElkGraphJson.g:2351:2: rule__NodeElement__Group_5__1__Impl rule__NodeElement__Group_5__2
            {
            pushFollow(FOLLOW_9);
            rule__NodeElement__Group_5__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_5__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_5__1"


    // $ANTLR start "rule__NodeElement__Group_5__1__Impl"
    // InternalElkGraphJson.g:2358:1: rule__NodeElement__Group_5__1__Impl : ( ':' ) ;
    public final void rule__NodeElement__Group_5__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2362:1: ( ( ':' ) )
            // InternalElkGraphJson.g:2363:1: ( ':' )
            {
            // InternalElkGraphJson.g:2363:1: ( ':' )
            // InternalElkGraphJson.g:2364:2: ':'
            {
             before(grammarAccess.getNodeElementAccess().getColonKeyword_5_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getNodeElementAccess().getColonKeyword_5_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_5__1__Impl"


    // $ANTLR start "rule__NodeElement__Group_5__2"
    // InternalElkGraphJson.g:2373:1: rule__NodeElement__Group_5__2 : rule__NodeElement__Group_5__2__Impl ;
    public final void rule__NodeElement__Group_5__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2377:1: ( rule__NodeElement__Group_5__2__Impl )
            // InternalElkGraphJson.g:2378:2: rule__NodeElement__Group_5__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_5__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_5__2"


    // $ANTLR start "rule__NodeElement__Group_5__2__Impl"
    // InternalElkGraphJson.g:2384:1: rule__NodeElement__Group_5__2__Impl : ( ruleElkNodeEdges ) ;
    public final void rule__NodeElement__Group_5__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2388:1: ( ( ruleElkNodeEdges ) )
            // InternalElkGraphJson.g:2389:1: ( ruleElkNodeEdges )
            {
            // InternalElkGraphJson.g:2389:1: ( ruleElkNodeEdges )
            // InternalElkGraphJson.g:2390:2: ruleElkNodeEdges
            {
             before(grammarAccess.getNodeElementAccess().getElkNodeEdgesParserRuleCall_5_2()); 
            pushFollow(FOLLOW_2);
            ruleElkNodeEdges();

            state._fsp--;

             after(grammarAccess.getNodeElementAccess().getElkNodeEdgesParserRuleCall_5_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_5__2__Impl"


    // $ANTLR start "rule__NodeElement__Group_6__0"
    // InternalElkGraphJson.g:2400:1: rule__NodeElement__Group_6__0 : rule__NodeElement__Group_6__0__Impl rule__NodeElement__Group_6__1 ;
    public final void rule__NodeElement__Group_6__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2404:1: ( rule__NodeElement__Group_6__0__Impl rule__NodeElement__Group_6__1 )
            // InternalElkGraphJson.g:2405:2: rule__NodeElement__Group_6__0__Impl rule__NodeElement__Group_6__1
            {
            pushFollow(FOLLOW_8);
            rule__NodeElement__Group_6__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_6__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_6__0"


    // $ANTLR start "rule__NodeElement__Group_6__0__Impl"
    // InternalElkGraphJson.g:2412:1: rule__NodeElement__Group_6__0__Impl : ( ruleKeyLayoutOptions ) ;
    public final void rule__NodeElement__Group_6__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2416:1: ( ( ruleKeyLayoutOptions ) )
            // InternalElkGraphJson.g:2417:1: ( ruleKeyLayoutOptions )
            {
            // InternalElkGraphJson.g:2417:1: ( ruleKeyLayoutOptions )
            // InternalElkGraphJson.g:2418:2: ruleKeyLayoutOptions
            {
             before(grammarAccess.getNodeElementAccess().getKeyLayoutOptionsParserRuleCall_6_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyLayoutOptions();

            state._fsp--;

             after(grammarAccess.getNodeElementAccess().getKeyLayoutOptionsParserRuleCall_6_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_6__0__Impl"


    // $ANTLR start "rule__NodeElement__Group_6__1"
    // InternalElkGraphJson.g:2427:1: rule__NodeElement__Group_6__1 : rule__NodeElement__Group_6__1__Impl rule__NodeElement__Group_6__2 ;
    public final void rule__NodeElement__Group_6__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2431:1: ( rule__NodeElement__Group_6__1__Impl rule__NodeElement__Group_6__2 )
            // InternalElkGraphJson.g:2432:2: rule__NodeElement__Group_6__1__Impl rule__NodeElement__Group_6__2
            {
            pushFollow(FOLLOW_3);
            rule__NodeElement__Group_6__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_6__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_6__1"


    // $ANTLR start "rule__NodeElement__Group_6__1__Impl"
    // InternalElkGraphJson.g:2439:1: rule__NodeElement__Group_6__1__Impl : ( ':' ) ;
    public final void rule__NodeElement__Group_6__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2443:1: ( ( ':' ) )
            // InternalElkGraphJson.g:2444:1: ( ':' )
            {
            // InternalElkGraphJson.g:2444:1: ( ':' )
            // InternalElkGraphJson.g:2445:2: ':'
            {
             before(grammarAccess.getNodeElementAccess().getColonKeyword_6_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getNodeElementAccess().getColonKeyword_6_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_6__1__Impl"


    // $ANTLR start "rule__NodeElement__Group_6__2"
    // InternalElkGraphJson.g:2454:1: rule__NodeElement__Group_6__2 : rule__NodeElement__Group_6__2__Impl ;
    public final void rule__NodeElement__Group_6__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2458:1: ( rule__NodeElement__Group_6__2__Impl )
            // InternalElkGraphJson.g:2459:2: rule__NodeElement__Group_6__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__NodeElement__Group_6__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_6__2"


    // $ANTLR start "rule__NodeElement__Group_6__2__Impl"
    // InternalElkGraphJson.g:2465:1: rule__NodeElement__Group_6__2__Impl : ( ruleElkGraphElementProperties ) ;
    public final void rule__NodeElement__Group_6__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2469:1: ( ( ruleElkGraphElementProperties ) )
            // InternalElkGraphJson.g:2470:1: ( ruleElkGraphElementProperties )
            {
            // InternalElkGraphJson.g:2470:1: ( ruleElkGraphElementProperties )
            // InternalElkGraphJson.g:2471:2: ruleElkGraphElementProperties
            {
             before(grammarAccess.getNodeElementAccess().getElkGraphElementPropertiesParserRuleCall_6_2()); 
            pushFollow(FOLLOW_2);
            ruleElkGraphElementProperties();

            state._fsp--;

             after(grammarAccess.getNodeElementAccess().getElkGraphElementPropertiesParserRuleCall_6_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__NodeElement__Group_6__2__Impl"


    // $ANTLR start "rule__ElkPort__Group__0"
    // InternalElkGraphJson.g:2481:1: rule__ElkPort__Group__0 : rule__ElkPort__Group__0__Impl rule__ElkPort__Group__1 ;
    public final void rule__ElkPort__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2485:1: ( rule__ElkPort__Group__0__Impl rule__ElkPort__Group__1 )
            // InternalElkGraphJson.g:2486:2: rule__ElkPort__Group__0__Impl rule__ElkPort__Group__1
            {
            pushFollow(FOLLOW_7);
            rule__ElkPort__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkPort__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group__0"


    // $ANTLR start "rule__ElkPort__Group__0__Impl"
    // InternalElkGraphJson.g:2493:1: rule__ElkPort__Group__0__Impl : ( '{' ) ;
    public final void rule__ElkPort__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2497:1: ( ( '{' ) )
            // InternalElkGraphJson.g:2498:1: ( '{' )
            {
            // InternalElkGraphJson.g:2498:1: ( '{' )
            // InternalElkGraphJson.g:2499:2: '{'
            {
             before(grammarAccess.getElkPortAccess().getLeftCurlyBracketKeyword_0()); 
            match(input,58,FOLLOW_2); 
             after(grammarAccess.getElkPortAccess().getLeftCurlyBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group__0__Impl"


    // $ANTLR start "rule__ElkPort__Group__1"
    // InternalElkGraphJson.g:2508:1: rule__ElkPort__Group__1 : rule__ElkPort__Group__1__Impl rule__ElkPort__Group__2 ;
    public final void rule__ElkPort__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2512:1: ( rule__ElkPort__Group__1__Impl rule__ElkPort__Group__2 )
            // InternalElkGraphJson.g:2513:2: rule__ElkPort__Group__1__Impl rule__ElkPort__Group__2
            {
            pushFollow(FOLLOW_10);
            rule__ElkPort__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkPort__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group__1"


    // $ANTLR start "rule__ElkPort__Group__1__Impl"
    // InternalElkGraphJson.g:2520:1: rule__ElkPort__Group__1__Impl : ( rulePortElement ) ;
    public final void rule__ElkPort__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2524:1: ( ( rulePortElement ) )
            // InternalElkGraphJson.g:2525:1: ( rulePortElement )
            {
            // InternalElkGraphJson.g:2525:1: ( rulePortElement )
            // InternalElkGraphJson.g:2526:2: rulePortElement
            {
             before(grammarAccess.getElkPortAccess().getPortElementParserRuleCall_1()); 
            pushFollow(FOLLOW_2);
            rulePortElement();

            state._fsp--;

             after(grammarAccess.getElkPortAccess().getPortElementParserRuleCall_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group__1__Impl"


    // $ANTLR start "rule__ElkPort__Group__2"
    // InternalElkGraphJson.g:2535:1: rule__ElkPort__Group__2 : rule__ElkPort__Group__2__Impl rule__ElkPort__Group__3 ;
    public final void rule__ElkPort__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2539:1: ( rule__ElkPort__Group__2__Impl rule__ElkPort__Group__3 )
            // InternalElkGraphJson.g:2540:2: rule__ElkPort__Group__2__Impl rule__ElkPort__Group__3
            {
            pushFollow(FOLLOW_10);
            rule__ElkPort__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkPort__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group__2"


    // $ANTLR start "rule__ElkPort__Group__2__Impl"
    // InternalElkGraphJson.g:2547:1: rule__ElkPort__Group__2__Impl : ( ( rule__ElkPort__Group_2__0 )* ) ;
    public final void rule__ElkPort__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2551:1: ( ( ( rule__ElkPort__Group_2__0 )* ) )
            // InternalElkGraphJson.g:2552:1: ( ( rule__ElkPort__Group_2__0 )* )
            {
            // InternalElkGraphJson.g:2552:1: ( ( rule__ElkPort__Group_2__0 )* )
            // InternalElkGraphJson.g:2553:2: ( rule__ElkPort__Group_2__0 )*
            {
             before(grammarAccess.getElkPortAccess().getGroup_2()); 
            // InternalElkGraphJson.g:2554:2: ( rule__ElkPort__Group_2__0 )*
            loop30:
            do {
                int alt30=2;
                int LA30_0 = input.LA(1);

                if ( (LA30_0==59) ) {
                    int LA30_1 = input.LA(2);

                    if ( ((LA30_1>=RULE_STRING && LA30_1<=RULE_ID)||(LA30_1>=22 && LA30_1<=24)||(LA30_1>=28 && LA30_1<=48)) ) {
                        alt30=1;
                    }


                }


                switch (alt30) {
            	case 1 :
                    // InternalElkGraphJson.g:2554:3: rule__ElkPort__Group_2__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__ElkPort__Group_2__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop30;
                }
            } while (true);

             after(grammarAccess.getElkPortAccess().getGroup_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group__2__Impl"


    // $ANTLR start "rule__ElkPort__Group__3"
    // InternalElkGraphJson.g:2562:1: rule__ElkPort__Group__3 : rule__ElkPort__Group__3__Impl rule__ElkPort__Group__4 ;
    public final void rule__ElkPort__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2566:1: ( rule__ElkPort__Group__3__Impl rule__ElkPort__Group__4 )
            // InternalElkGraphJson.g:2567:2: rule__ElkPort__Group__3__Impl rule__ElkPort__Group__4
            {
            pushFollow(FOLLOW_10);
            rule__ElkPort__Group__3__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkPort__Group__4();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group__3"


    // $ANTLR start "rule__ElkPort__Group__3__Impl"
    // InternalElkGraphJson.g:2574:1: rule__ElkPort__Group__3__Impl : ( ( ',' )? ) ;
    public final void rule__ElkPort__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2578:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:2579:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:2579:1: ( ( ',' )? )
            // InternalElkGraphJson.g:2580:2: ( ',' )?
            {
             before(grammarAccess.getElkPortAccess().getCommaKeyword_3()); 
            // InternalElkGraphJson.g:2581:2: ( ',' )?
            int alt31=2;
            int LA31_0 = input.LA(1);

            if ( (LA31_0==59) ) {
                alt31=1;
            }
            switch (alt31) {
                case 1 :
                    // InternalElkGraphJson.g:2581:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getElkPortAccess().getCommaKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group__3__Impl"


    // $ANTLR start "rule__ElkPort__Group__4"
    // InternalElkGraphJson.g:2589:1: rule__ElkPort__Group__4 : rule__ElkPort__Group__4__Impl ;
    public final void rule__ElkPort__Group__4() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2593:1: ( rule__ElkPort__Group__4__Impl )
            // InternalElkGraphJson.g:2594:2: rule__ElkPort__Group__4__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkPort__Group__4__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group__4"


    // $ANTLR start "rule__ElkPort__Group__4__Impl"
    // InternalElkGraphJson.g:2600:1: rule__ElkPort__Group__4__Impl : ( '}' ) ;
    public final void rule__ElkPort__Group__4__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2604:1: ( ( '}' ) )
            // InternalElkGraphJson.g:2605:1: ( '}' )
            {
            // InternalElkGraphJson.g:2605:1: ( '}' )
            // InternalElkGraphJson.g:2606:2: '}'
            {
             before(grammarAccess.getElkPortAccess().getRightCurlyBracketKeyword_4()); 
            match(input,60,FOLLOW_2); 
             after(grammarAccess.getElkPortAccess().getRightCurlyBracketKeyword_4()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group__4__Impl"


    // $ANTLR start "rule__ElkPort__Group_2__0"
    // InternalElkGraphJson.g:2616:1: rule__ElkPort__Group_2__0 : rule__ElkPort__Group_2__0__Impl rule__ElkPort__Group_2__1 ;
    public final void rule__ElkPort__Group_2__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2620:1: ( rule__ElkPort__Group_2__0__Impl rule__ElkPort__Group_2__1 )
            // InternalElkGraphJson.g:2621:2: rule__ElkPort__Group_2__0__Impl rule__ElkPort__Group_2__1
            {
            pushFollow(FOLLOW_7);
            rule__ElkPort__Group_2__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkPort__Group_2__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group_2__0"


    // $ANTLR start "rule__ElkPort__Group_2__0__Impl"
    // InternalElkGraphJson.g:2628:1: rule__ElkPort__Group_2__0__Impl : ( ',' ) ;
    public final void rule__ElkPort__Group_2__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2632:1: ( ( ',' ) )
            // InternalElkGraphJson.g:2633:1: ( ',' )
            {
            // InternalElkGraphJson.g:2633:1: ( ',' )
            // InternalElkGraphJson.g:2634:2: ','
            {
             before(grammarAccess.getElkPortAccess().getCommaKeyword_2_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getElkPortAccess().getCommaKeyword_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group_2__0__Impl"


    // $ANTLR start "rule__ElkPort__Group_2__1"
    // InternalElkGraphJson.g:2643:1: rule__ElkPort__Group_2__1 : rule__ElkPort__Group_2__1__Impl ;
    public final void rule__ElkPort__Group_2__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2647:1: ( rule__ElkPort__Group_2__1__Impl )
            // InternalElkGraphJson.g:2648:2: rule__ElkPort__Group_2__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkPort__Group_2__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group_2__1"


    // $ANTLR start "rule__ElkPort__Group_2__1__Impl"
    // InternalElkGraphJson.g:2654:1: rule__ElkPort__Group_2__1__Impl : ( rulePortElement ) ;
    public final void rule__ElkPort__Group_2__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2658:1: ( ( rulePortElement ) )
            // InternalElkGraphJson.g:2659:1: ( rulePortElement )
            {
            // InternalElkGraphJson.g:2659:1: ( rulePortElement )
            // InternalElkGraphJson.g:2660:2: rulePortElement
            {
             before(grammarAccess.getElkPortAccess().getPortElementParserRuleCall_2_1()); 
            pushFollow(FOLLOW_2);
            rulePortElement();

            state._fsp--;

             after(grammarAccess.getElkPortAccess().getPortElementParserRuleCall_2_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkPort__Group_2__1__Impl"


    // $ANTLR start "rule__PortElement__Group_2__0"
    // InternalElkGraphJson.g:2670:1: rule__PortElement__Group_2__0 : rule__PortElement__Group_2__0__Impl rule__PortElement__Group_2__1 ;
    public final void rule__PortElement__Group_2__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2674:1: ( rule__PortElement__Group_2__0__Impl rule__PortElement__Group_2__1 )
            // InternalElkGraphJson.g:2675:2: rule__PortElement__Group_2__0__Impl rule__PortElement__Group_2__1
            {
            pushFollow(FOLLOW_8);
            rule__PortElement__Group_2__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__PortElement__Group_2__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_2__0"


    // $ANTLR start "rule__PortElement__Group_2__0__Impl"
    // InternalElkGraphJson.g:2682:1: rule__PortElement__Group_2__0__Impl : ( ruleKeyLabels ) ;
    public final void rule__PortElement__Group_2__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2686:1: ( ( ruleKeyLabels ) )
            // InternalElkGraphJson.g:2687:1: ( ruleKeyLabels )
            {
            // InternalElkGraphJson.g:2687:1: ( ruleKeyLabels )
            // InternalElkGraphJson.g:2688:2: ruleKeyLabels
            {
             before(grammarAccess.getPortElementAccess().getKeyLabelsParserRuleCall_2_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyLabels();

            state._fsp--;

             after(grammarAccess.getPortElementAccess().getKeyLabelsParserRuleCall_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_2__0__Impl"


    // $ANTLR start "rule__PortElement__Group_2__1"
    // InternalElkGraphJson.g:2697:1: rule__PortElement__Group_2__1 : rule__PortElement__Group_2__1__Impl rule__PortElement__Group_2__2 ;
    public final void rule__PortElement__Group_2__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2701:1: ( rule__PortElement__Group_2__1__Impl rule__PortElement__Group_2__2 )
            // InternalElkGraphJson.g:2702:2: rule__PortElement__Group_2__1__Impl rule__PortElement__Group_2__2
            {
            pushFollow(FOLLOW_9);
            rule__PortElement__Group_2__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__PortElement__Group_2__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_2__1"


    // $ANTLR start "rule__PortElement__Group_2__1__Impl"
    // InternalElkGraphJson.g:2709:1: rule__PortElement__Group_2__1__Impl : ( ':' ) ;
    public final void rule__PortElement__Group_2__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2713:1: ( ( ':' ) )
            // InternalElkGraphJson.g:2714:1: ( ':' )
            {
            // InternalElkGraphJson.g:2714:1: ( ':' )
            // InternalElkGraphJson.g:2715:2: ':'
            {
             before(grammarAccess.getPortElementAccess().getColonKeyword_2_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getPortElementAccess().getColonKeyword_2_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_2__1__Impl"


    // $ANTLR start "rule__PortElement__Group_2__2"
    // InternalElkGraphJson.g:2724:1: rule__PortElement__Group_2__2 : rule__PortElement__Group_2__2__Impl ;
    public final void rule__PortElement__Group_2__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2728:1: ( rule__PortElement__Group_2__2__Impl )
            // InternalElkGraphJson.g:2729:2: rule__PortElement__Group_2__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__PortElement__Group_2__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_2__2"


    // $ANTLR start "rule__PortElement__Group_2__2__Impl"
    // InternalElkGraphJson.g:2735:1: rule__PortElement__Group_2__2__Impl : ( ruleElkGraphElementLabels ) ;
    public final void rule__PortElement__Group_2__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2739:1: ( ( ruleElkGraphElementLabels ) )
            // InternalElkGraphJson.g:2740:1: ( ruleElkGraphElementLabels )
            {
            // InternalElkGraphJson.g:2740:1: ( ruleElkGraphElementLabels )
            // InternalElkGraphJson.g:2741:2: ruleElkGraphElementLabels
            {
             before(grammarAccess.getPortElementAccess().getElkGraphElementLabelsParserRuleCall_2_2()); 
            pushFollow(FOLLOW_2);
            ruleElkGraphElementLabels();

            state._fsp--;

             after(grammarAccess.getPortElementAccess().getElkGraphElementLabelsParserRuleCall_2_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_2__2__Impl"


    // $ANTLR start "rule__PortElement__Group_3__0"
    // InternalElkGraphJson.g:2751:1: rule__PortElement__Group_3__0 : rule__PortElement__Group_3__0__Impl rule__PortElement__Group_3__1 ;
    public final void rule__PortElement__Group_3__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2755:1: ( rule__PortElement__Group_3__0__Impl rule__PortElement__Group_3__1 )
            // InternalElkGraphJson.g:2756:2: rule__PortElement__Group_3__0__Impl rule__PortElement__Group_3__1
            {
            pushFollow(FOLLOW_8);
            rule__PortElement__Group_3__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__PortElement__Group_3__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_3__0"


    // $ANTLR start "rule__PortElement__Group_3__0__Impl"
    // InternalElkGraphJson.g:2763:1: rule__PortElement__Group_3__0__Impl : ( ruleKeyLayoutOptions ) ;
    public final void rule__PortElement__Group_3__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2767:1: ( ( ruleKeyLayoutOptions ) )
            // InternalElkGraphJson.g:2768:1: ( ruleKeyLayoutOptions )
            {
            // InternalElkGraphJson.g:2768:1: ( ruleKeyLayoutOptions )
            // InternalElkGraphJson.g:2769:2: ruleKeyLayoutOptions
            {
             before(grammarAccess.getPortElementAccess().getKeyLayoutOptionsParserRuleCall_3_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyLayoutOptions();

            state._fsp--;

             after(grammarAccess.getPortElementAccess().getKeyLayoutOptionsParserRuleCall_3_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_3__0__Impl"


    // $ANTLR start "rule__PortElement__Group_3__1"
    // InternalElkGraphJson.g:2778:1: rule__PortElement__Group_3__1 : rule__PortElement__Group_3__1__Impl rule__PortElement__Group_3__2 ;
    public final void rule__PortElement__Group_3__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2782:1: ( rule__PortElement__Group_3__1__Impl rule__PortElement__Group_3__2 )
            // InternalElkGraphJson.g:2783:2: rule__PortElement__Group_3__1__Impl rule__PortElement__Group_3__2
            {
            pushFollow(FOLLOW_3);
            rule__PortElement__Group_3__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__PortElement__Group_3__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_3__1"


    // $ANTLR start "rule__PortElement__Group_3__1__Impl"
    // InternalElkGraphJson.g:2790:1: rule__PortElement__Group_3__1__Impl : ( ':' ) ;
    public final void rule__PortElement__Group_3__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2794:1: ( ( ':' ) )
            // InternalElkGraphJson.g:2795:1: ( ':' )
            {
            // InternalElkGraphJson.g:2795:1: ( ':' )
            // InternalElkGraphJson.g:2796:2: ':'
            {
             before(grammarAccess.getPortElementAccess().getColonKeyword_3_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getPortElementAccess().getColonKeyword_3_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_3__1__Impl"


    // $ANTLR start "rule__PortElement__Group_3__2"
    // InternalElkGraphJson.g:2805:1: rule__PortElement__Group_3__2 : rule__PortElement__Group_3__2__Impl ;
    public final void rule__PortElement__Group_3__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2809:1: ( rule__PortElement__Group_3__2__Impl )
            // InternalElkGraphJson.g:2810:2: rule__PortElement__Group_3__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__PortElement__Group_3__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_3__2"


    // $ANTLR start "rule__PortElement__Group_3__2__Impl"
    // InternalElkGraphJson.g:2816:1: rule__PortElement__Group_3__2__Impl : ( ruleElkGraphElementProperties ) ;
    public final void rule__PortElement__Group_3__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2820:1: ( ( ruleElkGraphElementProperties ) )
            // InternalElkGraphJson.g:2821:1: ( ruleElkGraphElementProperties )
            {
            // InternalElkGraphJson.g:2821:1: ( ruleElkGraphElementProperties )
            // InternalElkGraphJson.g:2822:2: ruleElkGraphElementProperties
            {
             before(grammarAccess.getPortElementAccess().getElkGraphElementPropertiesParserRuleCall_3_2()); 
            pushFollow(FOLLOW_2);
            ruleElkGraphElementProperties();

            state._fsp--;

             after(grammarAccess.getPortElementAccess().getElkGraphElementPropertiesParserRuleCall_3_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__PortElement__Group_3__2__Impl"


    // $ANTLR start "rule__ElkLabel__Group__0"
    // InternalElkGraphJson.g:2832:1: rule__ElkLabel__Group__0 : rule__ElkLabel__Group__0__Impl rule__ElkLabel__Group__1 ;
    public final void rule__ElkLabel__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2836:1: ( rule__ElkLabel__Group__0__Impl rule__ElkLabel__Group__1 )
            // InternalElkGraphJson.g:2837:2: rule__ElkLabel__Group__0__Impl rule__ElkLabel__Group__1
            {
            pushFollow(FOLLOW_11);
            rule__ElkLabel__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkLabel__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group__0"


    // $ANTLR start "rule__ElkLabel__Group__0__Impl"
    // InternalElkGraphJson.g:2844:1: rule__ElkLabel__Group__0__Impl : ( '{' ) ;
    public final void rule__ElkLabel__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2848:1: ( ( '{' ) )
            // InternalElkGraphJson.g:2849:1: ( '{' )
            {
            // InternalElkGraphJson.g:2849:1: ( '{' )
            // InternalElkGraphJson.g:2850:2: '{'
            {
             before(grammarAccess.getElkLabelAccess().getLeftCurlyBracketKeyword_0()); 
            match(input,58,FOLLOW_2); 
             after(grammarAccess.getElkLabelAccess().getLeftCurlyBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group__0__Impl"


    // $ANTLR start "rule__ElkLabel__Group__1"
    // InternalElkGraphJson.g:2859:1: rule__ElkLabel__Group__1 : rule__ElkLabel__Group__1__Impl rule__ElkLabel__Group__2 ;
    public final void rule__ElkLabel__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2863:1: ( rule__ElkLabel__Group__1__Impl rule__ElkLabel__Group__2 )
            // InternalElkGraphJson.g:2864:2: rule__ElkLabel__Group__1__Impl rule__ElkLabel__Group__2
            {
            pushFollow(FOLLOW_10);
            rule__ElkLabel__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkLabel__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group__1"


    // $ANTLR start "rule__ElkLabel__Group__1__Impl"
    // InternalElkGraphJson.g:2871:1: rule__ElkLabel__Group__1__Impl : ( ruleLabelElement ) ;
    public final void rule__ElkLabel__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2875:1: ( ( ruleLabelElement ) )
            // InternalElkGraphJson.g:2876:1: ( ruleLabelElement )
            {
            // InternalElkGraphJson.g:2876:1: ( ruleLabelElement )
            // InternalElkGraphJson.g:2877:2: ruleLabelElement
            {
             before(grammarAccess.getElkLabelAccess().getLabelElementParserRuleCall_1()); 
            pushFollow(FOLLOW_2);
            ruleLabelElement();

            state._fsp--;

             after(grammarAccess.getElkLabelAccess().getLabelElementParserRuleCall_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group__1__Impl"


    // $ANTLR start "rule__ElkLabel__Group__2"
    // InternalElkGraphJson.g:2886:1: rule__ElkLabel__Group__2 : rule__ElkLabel__Group__2__Impl rule__ElkLabel__Group__3 ;
    public final void rule__ElkLabel__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2890:1: ( rule__ElkLabel__Group__2__Impl rule__ElkLabel__Group__3 )
            // InternalElkGraphJson.g:2891:2: rule__ElkLabel__Group__2__Impl rule__ElkLabel__Group__3
            {
            pushFollow(FOLLOW_10);
            rule__ElkLabel__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkLabel__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group__2"


    // $ANTLR start "rule__ElkLabel__Group__2__Impl"
    // InternalElkGraphJson.g:2898:1: rule__ElkLabel__Group__2__Impl : ( ( rule__ElkLabel__Group_2__0 )* ) ;
    public final void rule__ElkLabel__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2902:1: ( ( ( rule__ElkLabel__Group_2__0 )* ) )
            // InternalElkGraphJson.g:2903:1: ( ( rule__ElkLabel__Group_2__0 )* )
            {
            // InternalElkGraphJson.g:2903:1: ( ( rule__ElkLabel__Group_2__0 )* )
            // InternalElkGraphJson.g:2904:2: ( rule__ElkLabel__Group_2__0 )*
            {
             before(grammarAccess.getElkLabelAccess().getGroup_2()); 
            // InternalElkGraphJson.g:2905:2: ( rule__ElkLabel__Group_2__0 )*
            loop32:
            do {
                int alt32=2;
                int LA32_0 = input.LA(1);

                if ( (LA32_0==59) ) {
                    int LA32_1 = input.LA(2);

                    if ( ((LA32_1>=RULE_STRING && LA32_1<=RULE_ID)||(LA32_1>=22 && LA32_1<=24)||(LA32_1>=28 && LA32_1<=48)||(LA32_1>=55 && LA32_1<=57)) ) {
                        alt32=1;
                    }


                }


                switch (alt32) {
            	case 1 :
                    // InternalElkGraphJson.g:2905:3: rule__ElkLabel__Group_2__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__ElkLabel__Group_2__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop32;
                }
            } while (true);

             after(grammarAccess.getElkLabelAccess().getGroup_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group__2__Impl"


    // $ANTLR start "rule__ElkLabel__Group__3"
    // InternalElkGraphJson.g:2913:1: rule__ElkLabel__Group__3 : rule__ElkLabel__Group__3__Impl rule__ElkLabel__Group__4 ;
    public final void rule__ElkLabel__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2917:1: ( rule__ElkLabel__Group__3__Impl rule__ElkLabel__Group__4 )
            // InternalElkGraphJson.g:2918:2: rule__ElkLabel__Group__3__Impl rule__ElkLabel__Group__4
            {
            pushFollow(FOLLOW_10);
            rule__ElkLabel__Group__3__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkLabel__Group__4();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group__3"


    // $ANTLR start "rule__ElkLabel__Group__3__Impl"
    // InternalElkGraphJson.g:2925:1: rule__ElkLabel__Group__3__Impl : ( ( ',' )? ) ;
    public final void rule__ElkLabel__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2929:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:2930:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:2930:1: ( ( ',' )? )
            // InternalElkGraphJson.g:2931:2: ( ',' )?
            {
             before(grammarAccess.getElkLabelAccess().getCommaKeyword_3()); 
            // InternalElkGraphJson.g:2932:2: ( ',' )?
            int alt33=2;
            int LA33_0 = input.LA(1);

            if ( (LA33_0==59) ) {
                alt33=1;
            }
            switch (alt33) {
                case 1 :
                    // InternalElkGraphJson.g:2932:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getElkLabelAccess().getCommaKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group__3__Impl"


    // $ANTLR start "rule__ElkLabel__Group__4"
    // InternalElkGraphJson.g:2940:1: rule__ElkLabel__Group__4 : rule__ElkLabel__Group__4__Impl ;
    public final void rule__ElkLabel__Group__4() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2944:1: ( rule__ElkLabel__Group__4__Impl )
            // InternalElkGraphJson.g:2945:2: rule__ElkLabel__Group__4__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkLabel__Group__4__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group__4"


    // $ANTLR start "rule__ElkLabel__Group__4__Impl"
    // InternalElkGraphJson.g:2951:1: rule__ElkLabel__Group__4__Impl : ( '}' ) ;
    public final void rule__ElkLabel__Group__4__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2955:1: ( ( '}' ) )
            // InternalElkGraphJson.g:2956:1: ( '}' )
            {
            // InternalElkGraphJson.g:2956:1: ( '}' )
            // InternalElkGraphJson.g:2957:2: '}'
            {
             before(grammarAccess.getElkLabelAccess().getRightCurlyBracketKeyword_4()); 
            match(input,60,FOLLOW_2); 
             after(grammarAccess.getElkLabelAccess().getRightCurlyBracketKeyword_4()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group__4__Impl"


    // $ANTLR start "rule__ElkLabel__Group_2__0"
    // InternalElkGraphJson.g:2967:1: rule__ElkLabel__Group_2__0 : rule__ElkLabel__Group_2__0__Impl rule__ElkLabel__Group_2__1 ;
    public final void rule__ElkLabel__Group_2__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2971:1: ( rule__ElkLabel__Group_2__0__Impl rule__ElkLabel__Group_2__1 )
            // InternalElkGraphJson.g:2972:2: rule__ElkLabel__Group_2__0__Impl rule__ElkLabel__Group_2__1
            {
            pushFollow(FOLLOW_11);
            rule__ElkLabel__Group_2__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkLabel__Group_2__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group_2__0"


    // $ANTLR start "rule__ElkLabel__Group_2__0__Impl"
    // InternalElkGraphJson.g:2979:1: rule__ElkLabel__Group_2__0__Impl : ( ',' ) ;
    public final void rule__ElkLabel__Group_2__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2983:1: ( ( ',' ) )
            // InternalElkGraphJson.g:2984:1: ( ',' )
            {
            // InternalElkGraphJson.g:2984:1: ( ',' )
            // InternalElkGraphJson.g:2985:2: ','
            {
             before(grammarAccess.getElkLabelAccess().getCommaKeyword_2_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getElkLabelAccess().getCommaKeyword_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group_2__0__Impl"


    // $ANTLR start "rule__ElkLabel__Group_2__1"
    // InternalElkGraphJson.g:2994:1: rule__ElkLabel__Group_2__1 : rule__ElkLabel__Group_2__1__Impl ;
    public final void rule__ElkLabel__Group_2__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:2998:1: ( rule__ElkLabel__Group_2__1__Impl )
            // InternalElkGraphJson.g:2999:2: rule__ElkLabel__Group_2__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkLabel__Group_2__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group_2__1"


    // $ANTLR start "rule__ElkLabel__Group_2__1__Impl"
    // InternalElkGraphJson.g:3005:1: rule__ElkLabel__Group_2__1__Impl : ( ruleLabelElement ) ;
    public final void rule__ElkLabel__Group_2__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3009:1: ( ( ruleLabelElement ) )
            // InternalElkGraphJson.g:3010:1: ( ruleLabelElement )
            {
            // InternalElkGraphJson.g:3010:1: ( ruleLabelElement )
            // InternalElkGraphJson.g:3011:2: ruleLabelElement
            {
             before(grammarAccess.getElkLabelAccess().getLabelElementParserRuleCall_2_1()); 
            pushFollow(FOLLOW_2);
            ruleLabelElement();

            state._fsp--;

             after(grammarAccess.getElkLabelAccess().getLabelElementParserRuleCall_2_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkLabel__Group_2__1__Impl"


    // $ANTLR start "rule__LabelElement__Group_2__0"
    // InternalElkGraphJson.g:3021:1: rule__LabelElement__Group_2__0 : rule__LabelElement__Group_2__0__Impl rule__LabelElement__Group_2__1 ;
    public final void rule__LabelElement__Group_2__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3025:1: ( rule__LabelElement__Group_2__0__Impl rule__LabelElement__Group_2__1 )
            // InternalElkGraphJson.g:3026:2: rule__LabelElement__Group_2__0__Impl rule__LabelElement__Group_2__1
            {
            pushFollow(FOLLOW_8);
            rule__LabelElement__Group_2__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__LabelElement__Group_2__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_2__0"


    // $ANTLR start "rule__LabelElement__Group_2__0__Impl"
    // InternalElkGraphJson.g:3033:1: rule__LabelElement__Group_2__0__Impl : ( ruleKeyText ) ;
    public final void rule__LabelElement__Group_2__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3037:1: ( ( ruleKeyText ) )
            // InternalElkGraphJson.g:3038:1: ( ruleKeyText )
            {
            // InternalElkGraphJson.g:3038:1: ( ruleKeyText )
            // InternalElkGraphJson.g:3039:2: ruleKeyText
            {
             before(grammarAccess.getLabelElementAccess().getKeyTextParserRuleCall_2_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyText();

            state._fsp--;

             after(grammarAccess.getLabelElementAccess().getKeyTextParserRuleCall_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_2__0__Impl"


    // $ANTLR start "rule__LabelElement__Group_2__1"
    // InternalElkGraphJson.g:3048:1: rule__LabelElement__Group_2__1 : rule__LabelElement__Group_2__1__Impl rule__LabelElement__Group_2__2 ;
    public final void rule__LabelElement__Group_2__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3052:1: ( rule__LabelElement__Group_2__1__Impl rule__LabelElement__Group_2__2 )
            // InternalElkGraphJson.g:3053:2: rule__LabelElement__Group_2__1__Impl rule__LabelElement__Group_2__2
            {
            pushFollow(FOLLOW_12);
            rule__LabelElement__Group_2__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__LabelElement__Group_2__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_2__1"


    // $ANTLR start "rule__LabelElement__Group_2__1__Impl"
    // InternalElkGraphJson.g:3060:1: rule__LabelElement__Group_2__1__Impl : ( ':' ) ;
    public final void rule__LabelElement__Group_2__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3064:1: ( ( ':' ) )
            // InternalElkGraphJson.g:3065:1: ( ':' )
            {
            // InternalElkGraphJson.g:3065:1: ( ':' )
            // InternalElkGraphJson.g:3066:2: ':'
            {
             before(grammarAccess.getLabelElementAccess().getColonKeyword_2_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getLabelElementAccess().getColonKeyword_2_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_2__1__Impl"


    // $ANTLR start "rule__LabelElement__Group_2__2"
    // InternalElkGraphJson.g:3075:1: rule__LabelElement__Group_2__2 : rule__LabelElement__Group_2__2__Impl ;
    public final void rule__LabelElement__Group_2__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3079:1: ( rule__LabelElement__Group_2__2__Impl )
            // InternalElkGraphJson.g:3080:2: rule__LabelElement__Group_2__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__LabelElement__Group_2__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_2__2"


    // $ANTLR start "rule__LabelElement__Group_2__2__Impl"
    // InternalElkGraphJson.g:3086:1: rule__LabelElement__Group_2__2__Impl : ( ( rule__LabelElement__TextAssignment_2_2 ) ) ;
    public final void rule__LabelElement__Group_2__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3090:1: ( ( ( rule__LabelElement__TextAssignment_2_2 ) ) )
            // InternalElkGraphJson.g:3091:1: ( ( rule__LabelElement__TextAssignment_2_2 ) )
            {
            // InternalElkGraphJson.g:3091:1: ( ( rule__LabelElement__TextAssignment_2_2 ) )
            // InternalElkGraphJson.g:3092:2: ( rule__LabelElement__TextAssignment_2_2 )
            {
             before(grammarAccess.getLabelElementAccess().getTextAssignment_2_2()); 
            // InternalElkGraphJson.g:3093:2: ( rule__LabelElement__TextAssignment_2_2 )
            // InternalElkGraphJson.g:3093:3: rule__LabelElement__TextAssignment_2_2
            {
            pushFollow(FOLLOW_2);
            rule__LabelElement__TextAssignment_2_2();

            state._fsp--;


            }

             after(grammarAccess.getLabelElementAccess().getTextAssignment_2_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_2__2__Impl"


    // $ANTLR start "rule__LabelElement__Group_3__0"
    // InternalElkGraphJson.g:3102:1: rule__LabelElement__Group_3__0 : rule__LabelElement__Group_3__0__Impl rule__LabelElement__Group_3__1 ;
    public final void rule__LabelElement__Group_3__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3106:1: ( rule__LabelElement__Group_3__0__Impl rule__LabelElement__Group_3__1 )
            // InternalElkGraphJson.g:3107:2: rule__LabelElement__Group_3__0__Impl rule__LabelElement__Group_3__1
            {
            pushFollow(FOLLOW_8);
            rule__LabelElement__Group_3__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__LabelElement__Group_3__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_3__0"


    // $ANTLR start "rule__LabelElement__Group_3__0__Impl"
    // InternalElkGraphJson.g:3114:1: rule__LabelElement__Group_3__0__Impl : ( ruleKeyLabels ) ;
    public final void rule__LabelElement__Group_3__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3118:1: ( ( ruleKeyLabels ) )
            // InternalElkGraphJson.g:3119:1: ( ruleKeyLabels )
            {
            // InternalElkGraphJson.g:3119:1: ( ruleKeyLabels )
            // InternalElkGraphJson.g:3120:2: ruleKeyLabels
            {
             before(grammarAccess.getLabelElementAccess().getKeyLabelsParserRuleCall_3_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyLabels();

            state._fsp--;

             after(grammarAccess.getLabelElementAccess().getKeyLabelsParserRuleCall_3_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_3__0__Impl"


    // $ANTLR start "rule__LabelElement__Group_3__1"
    // InternalElkGraphJson.g:3129:1: rule__LabelElement__Group_3__1 : rule__LabelElement__Group_3__1__Impl rule__LabelElement__Group_3__2 ;
    public final void rule__LabelElement__Group_3__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3133:1: ( rule__LabelElement__Group_3__1__Impl rule__LabelElement__Group_3__2 )
            // InternalElkGraphJson.g:3134:2: rule__LabelElement__Group_3__1__Impl rule__LabelElement__Group_3__2
            {
            pushFollow(FOLLOW_9);
            rule__LabelElement__Group_3__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__LabelElement__Group_3__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_3__1"


    // $ANTLR start "rule__LabelElement__Group_3__1__Impl"
    // InternalElkGraphJson.g:3141:1: rule__LabelElement__Group_3__1__Impl : ( ':' ) ;
    public final void rule__LabelElement__Group_3__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3145:1: ( ( ':' ) )
            // InternalElkGraphJson.g:3146:1: ( ':' )
            {
            // InternalElkGraphJson.g:3146:1: ( ':' )
            // InternalElkGraphJson.g:3147:2: ':'
            {
             before(grammarAccess.getLabelElementAccess().getColonKeyword_3_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getLabelElementAccess().getColonKeyword_3_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_3__1__Impl"


    // $ANTLR start "rule__LabelElement__Group_3__2"
    // InternalElkGraphJson.g:3156:1: rule__LabelElement__Group_3__2 : rule__LabelElement__Group_3__2__Impl ;
    public final void rule__LabelElement__Group_3__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3160:1: ( rule__LabelElement__Group_3__2__Impl )
            // InternalElkGraphJson.g:3161:2: rule__LabelElement__Group_3__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__LabelElement__Group_3__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_3__2"


    // $ANTLR start "rule__LabelElement__Group_3__2__Impl"
    // InternalElkGraphJson.g:3167:1: rule__LabelElement__Group_3__2__Impl : ( ruleElkGraphElementLabels ) ;
    public final void rule__LabelElement__Group_3__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3171:1: ( ( ruleElkGraphElementLabels ) )
            // InternalElkGraphJson.g:3172:1: ( ruleElkGraphElementLabels )
            {
            // InternalElkGraphJson.g:3172:1: ( ruleElkGraphElementLabels )
            // InternalElkGraphJson.g:3173:2: ruleElkGraphElementLabels
            {
             before(grammarAccess.getLabelElementAccess().getElkGraphElementLabelsParserRuleCall_3_2()); 
            pushFollow(FOLLOW_2);
            ruleElkGraphElementLabels();

            state._fsp--;

             after(grammarAccess.getLabelElementAccess().getElkGraphElementLabelsParserRuleCall_3_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_3__2__Impl"


    // $ANTLR start "rule__LabelElement__Group_4__0"
    // InternalElkGraphJson.g:3183:1: rule__LabelElement__Group_4__0 : rule__LabelElement__Group_4__0__Impl rule__LabelElement__Group_4__1 ;
    public final void rule__LabelElement__Group_4__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3187:1: ( rule__LabelElement__Group_4__0__Impl rule__LabelElement__Group_4__1 )
            // InternalElkGraphJson.g:3188:2: rule__LabelElement__Group_4__0__Impl rule__LabelElement__Group_4__1
            {
            pushFollow(FOLLOW_8);
            rule__LabelElement__Group_4__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__LabelElement__Group_4__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_4__0"


    // $ANTLR start "rule__LabelElement__Group_4__0__Impl"
    // InternalElkGraphJson.g:3195:1: rule__LabelElement__Group_4__0__Impl : ( ruleKeyLayoutOptions ) ;
    public final void rule__LabelElement__Group_4__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3199:1: ( ( ruleKeyLayoutOptions ) )
            // InternalElkGraphJson.g:3200:1: ( ruleKeyLayoutOptions )
            {
            // InternalElkGraphJson.g:3200:1: ( ruleKeyLayoutOptions )
            // InternalElkGraphJson.g:3201:2: ruleKeyLayoutOptions
            {
             before(grammarAccess.getLabelElementAccess().getKeyLayoutOptionsParserRuleCall_4_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyLayoutOptions();

            state._fsp--;

             after(grammarAccess.getLabelElementAccess().getKeyLayoutOptionsParserRuleCall_4_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_4__0__Impl"


    // $ANTLR start "rule__LabelElement__Group_4__1"
    // InternalElkGraphJson.g:3210:1: rule__LabelElement__Group_4__1 : rule__LabelElement__Group_4__1__Impl rule__LabelElement__Group_4__2 ;
    public final void rule__LabelElement__Group_4__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3214:1: ( rule__LabelElement__Group_4__1__Impl rule__LabelElement__Group_4__2 )
            // InternalElkGraphJson.g:3215:2: rule__LabelElement__Group_4__1__Impl rule__LabelElement__Group_4__2
            {
            pushFollow(FOLLOW_3);
            rule__LabelElement__Group_4__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__LabelElement__Group_4__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_4__1"


    // $ANTLR start "rule__LabelElement__Group_4__1__Impl"
    // InternalElkGraphJson.g:3222:1: rule__LabelElement__Group_4__1__Impl : ( ':' ) ;
    public final void rule__LabelElement__Group_4__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3226:1: ( ( ':' ) )
            // InternalElkGraphJson.g:3227:1: ( ':' )
            {
            // InternalElkGraphJson.g:3227:1: ( ':' )
            // InternalElkGraphJson.g:3228:2: ':'
            {
             before(grammarAccess.getLabelElementAccess().getColonKeyword_4_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getLabelElementAccess().getColonKeyword_4_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_4__1__Impl"


    // $ANTLR start "rule__LabelElement__Group_4__2"
    // InternalElkGraphJson.g:3237:1: rule__LabelElement__Group_4__2 : rule__LabelElement__Group_4__2__Impl ;
    public final void rule__LabelElement__Group_4__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3241:1: ( rule__LabelElement__Group_4__2__Impl )
            // InternalElkGraphJson.g:3242:2: rule__LabelElement__Group_4__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__LabelElement__Group_4__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_4__2"


    // $ANTLR start "rule__LabelElement__Group_4__2__Impl"
    // InternalElkGraphJson.g:3248:1: rule__LabelElement__Group_4__2__Impl : ( ruleElkGraphElementProperties ) ;
    public final void rule__LabelElement__Group_4__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3252:1: ( ( ruleElkGraphElementProperties ) )
            // InternalElkGraphJson.g:3253:1: ( ruleElkGraphElementProperties )
            {
            // InternalElkGraphJson.g:3253:1: ( ruleElkGraphElementProperties )
            // InternalElkGraphJson.g:3254:2: ruleElkGraphElementProperties
            {
             before(grammarAccess.getLabelElementAccess().getElkGraphElementPropertiesParserRuleCall_4_2()); 
            pushFollow(FOLLOW_2);
            ruleElkGraphElementProperties();

            state._fsp--;

             after(grammarAccess.getLabelElementAccess().getElkGraphElementPropertiesParserRuleCall_4_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__Group_4__2__Impl"


    // $ANTLR start "rule__ElkEdge__Group__0"
    // InternalElkGraphJson.g:3264:1: rule__ElkEdge__Group__0 : rule__ElkEdge__Group__0__Impl rule__ElkEdge__Group__1 ;
    public final void rule__ElkEdge__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3268:1: ( rule__ElkEdge__Group__0__Impl rule__ElkEdge__Group__1 )
            // InternalElkGraphJson.g:3269:2: rule__ElkEdge__Group__0__Impl rule__ElkEdge__Group__1
            {
            pushFollow(FOLLOW_13);
            rule__ElkEdge__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdge__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group__0"


    // $ANTLR start "rule__ElkEdge__Group__0__Impl"
    // InternalElkGraphJson.g:3276:1: rule__ElkEdge__Group__0__Impl : ( '{' ) ;
    public final void rule__ElkEdge__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3280:1: ( ( '{' ) )
            // InternalElkGraphJson.g:3281:1: ( '{' )
            {
            // InternalElkGraphJson.g:3281:1: ( '{' )
            // InternalElkGraphJson.g:3282:2: '{'
            {
             before(grammarAccess.getElkEdgeAccess().getLeftCurlyBracketKeyword_0()); 
            match(input,58,FOLLOW_2); 
             after(grammarAccess.getElkEdgeAccess().getLeftCurlyBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group__0__Impl"


    // $ANTLR start "rule__ElkEdge__Group__1"
    // InternalElkGraphJson.g:3291:1: rule__ElkEdge__Group__1 : rule__ElkEdge__Group__1__Impl rule__ElkEdge__Group__2 ;
    public final void rule__ElkEdge__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3295:1: ( rule__ElkEdge__Group__1__Impl rule__ElkEdge__Group__2 )
            // InternalElkGraphJson.g:3296:2: rule__ElkEdge__Group__1__Impl rule__ElkEdge__Group__2
            {
            pushFollow(FOLLOW_10);
            rule__ElkEdge__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdge__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group__1"


    // $ANTLR start "rule__ElkEdge__Group__1__Impl"
    // InternalElkGraphJson.g:3303:1: rule__ElkEdge__Group__1__Impl : ( ruleEdgeElement ) ;
    public final void rule__ElkEdge__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3307:1: ( ( ruleEdgeElement ) )
            // InternalElkGraphJson.g:3308:1: ( ruleEdgeElement )
            {
            // InternalElkGraphJson.g:3308:1: ( ruleEdgeElement )
            // InternalElkGraphJson.g:3309:2: ruleEdgeElement
            {
             before(grammarAccess.getElkEdgeAccess().getEdgeElementParserRuleCall_1()); 
            pushFollow(FOLLOW_2);
            ruleEdgeElement();

            state._fsp--;

             after(grammarAccess.getElkEdgeAccess().getEdgeElementParserRuleCall_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group__1__Impl"


    // $ANTLR start "rule__ElkEdge__Group__2"
    // InternalElkGraphJson.g:3318:1: rule__ElkEdge__Group__2 : rule__ElkEdge__Group__2__Impl rule__ElkEdge__Group__3 ;
    public final void rule__ElkEdge__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3322:1: ( rule__ElkEdge__Group__2__Impl rule__ElkEdge__Group__3 )
            // InternalElkGraphJson.g:3323:2: rule__ElkEdge__Group__2__Impl rule__ElkEdge__Group__3
            {
            pushFollow(FOLLOW_10);
            rule__ElkEdge__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdge__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group__2"


    // $ANTLR start "rule__ElkEdge__Group__2__Impl"
    // InternalElkGraphJson.g:3330:1: rule__ElkEdge__Group__2__Impl : ( ( rule__ElkEdge__Group_2__0 )* ) ;
    public final void rule__ElkEdge__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3334:1: ( ( ( rule__ElkEdge__Group_2__0 )* ) )
            // InternalElkGraphJson.g:3335:1: ( ( rule__ElkEdge__Group_2__0 )* )
            {
            // InternalElkGraphJson.g:3335:1: ( ( rule__ElkEdge__Group_2__0 )* )
            // InternalElkGraphJson.g:3336:2: ( rule__ElkEdge__Group_2__0 )*
            {
             before(grammarAccess.getElkEdgeAccess().getGroup_2()); 
            // InternalElkGraphJson.g:3337:2: ( rule__ElkEdge__Group_2__0 )*
            loop34:
            do {
                int alt34=2;
                int LA34_0 = input.LA(1);

                if ( (LA34_0==59) ) {
                    int LA34_1 = input.LA(2);

                    if ( ((LA34_1>=RULE_STRING && LA34_1<=RULE_ID)||(LA34_1>=22 && LA34_1<=24)||(LA34_1>=28 && LA34_1<=36)||(LA34_1>=49 && LA34_1<=54)) ) {
                        alt34=1;
                    }


                }


                switch (alt34) {
            	case 1 :
                    // InternalElkGraphJson.g:3337:3: rule__ElkEdge__Group_2__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__ElkEdge__Group_2__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop34;
                }
            } while (true);

             after(grammarAccess.getElkEdgeAccess().getGroup_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group__2__Impl"


    // $ANTLR start "rule__ElkEdge__Group__3"
    // InternalElkGraphJson.g:3345:1: rule__ElkEdge__Group__3 : rule__ElkEdge__Group__3__Impl rule__ElkEdge__Group__4 ;
    public final void rule__ElkEdge__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3349:1: ( rule__ElkEdge__Group__3__Impl rule__ElkEdge__Group__4 )
            // InternalElkGraphJson.g:3350:2: rule__ElkEdge__Group__3__Impl rule__ElkEdge__Group__4
            {
            pushFollow(FOLLOW_10);
            rule__ElkEdge__Group__3__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdge__Group__4();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group__3"


    // $ANTLR start "rule__ElkEdge__Group__3__Impl"
    // InternalElkGraphJson.g:3357:1: rule__ElkEdge__Group__3__Impl : ( ( ',' )? ) ;
    public final void rule__ElkEdge__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3361:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:3362:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:3362:1: ( ( ',' )? )
            // InternalElkGraphJson.g:3363:2: ( ',' )?
            {
             before(grammarAccess.getElkEdgeAccess().getCommaKeyword_3()); 
            // InternalElkGraphJson.g:3364:2: ( ',' )?
            int alt35=2;
            int LA35_0 = input.LA(1);

            if ( (LA35_0==59) ) {
                alt35=1;
            }
            switch (alt35) {
                case 1 :
                    // InternalElkGraphJson.g:3364:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getElkEdgeAccess().getCommaKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group__3__Impl"


    // $ANTLR start "rule__ElkEdge__Group__4"
    // InternalElkGraphJson.g:3372:1: rule__ElkEdge__Group__4 : rule__ElkEdge__Group__4__Impl ;
    public final void rule__ElkEdge__Group__4() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3376:1: ( rule__ElkEdge__Group__4__Impl )
            // InternalElkGraphJson.g:3377:2: rule__ElkEdge__Group__4__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdge__Group__4__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group__4"


    // $ANTLR start "rule__ElkEdge__Group__4__Impl"
    // InternalElkGraphJson.g:3383:1: rule__ElkEdge__Group__4__Impl : ( '}' ) ;
    public final void rule__ElkEdge__Group__4__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3387:1: ( ( '}' ) )
            // InternalElkGraphJson.g:3388:1: ( '}' )
            {
            // InternalElkGraphJson.g:3388:1: ( '}' )
            // InternalElkGraphJson.g:3389:2: '}'
            {
             before(grammarAccess.getElkEdgeAccess().getRightCurlyBracketKeyword_4()); 
            match(input,60,FOLLOW_2); 
             after(grammarAccess.getElkEdgeAccess().getRightCurlyBracketKeyword_4()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group__4__Impl"


    // $ANTLR start "rule__ElkEdge__Group_2__0"
    // InternalElkGraphJson.g:3399:1: rule__ElkEdge__Group_2__0 : rule__ElkEdge__Group_2__0__Impl rule__ElkEdge__Group_2__1 ;
    public final void rule__ElkEdge__Group_2__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3403:1: ( rule__ElkEdge__Group_2__0__Impl rule__ElkEdge__Group_2__1 )
            // InternalElkGraphJson.g:3404:2: rule__ElkEdge__Group_2__0__Impl rule__ElkEdge__Group_2__1
            {
            pushFollow(FOLLOW_13);
            rule__ElkEdge__Group_2__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdge__Group_2__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group_2__0"


    // $ANTLR start "rule__ElkEdge__Group_2__0__Impl"
    // InternalElkGraphJson.g:3411:1: rule__ElkEdge__Group_2__0__Impl : ( ',' ) ;
    public final void rule__ElkEdge__Group_2__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3415:1: ( ( ',' ) )
            // InternalElkGraphJson.g:3416:1: ( ',' )
            {
            // InternalElkGraphJson.g:3416:1: ( ',' )
            // InternalElkGraphJson.g:3417:2: ','
            {
             before(grammarAccess.getElkEdgeAccess().getCommaKeyword_2_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getElkEdgeAccess().getCommaKeyword_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group_2__0__Impl"


    // $ANTLR start "rule__ElkEdge__Group_2__1"
    // InternalElkGraphJson.g:3426:1: rule__ElkEdge__Group_2__1 : rule__ElkEdge__Group_2__1__Impl ;
    public final void rule__ElkEdge__Group_2__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3430:1: ( rule__ElkEdge__Group_2__1__Impl )
            // InternalElkGraphJson.g:3431:2: rule__ElkEdge__Group_2__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdge__Group_2__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group_2__1"


    // $ANTLR start "rule__ElkEdge__Group_2__1__Impl"
    // InternalElkGraphJson.g:3437:1: rule__ElkEdge__Group_2__1__Impl : ( ruleEdgeElement ) ;
    public final void rule__ElkEdge__Group_2__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3441:1: ( ( ruleEdgeElement ) )
            // InternalElkGraphJson.g:3442:1: ( ruleEdgeElement )
            {
            // InternalElkGraphJson.g:3442:1: ( ruleEdgeElement )
            // InternalElkGraphJson.g:3443:2: ruleEdgeElement
            {
             before(grammarAccess.getElkEdgeAccess().getEdgeElementParserRuleCall_2_1()); 
            pushFollow(FOLLOW_2);
            ruleEdgeElement();

            state._fsp--;

             after(grammarAccess.getElkEdgeAccess().getEdgeElementParserRuleCall_2_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdge__Group_2__1__Impl"


    // $ANTLR start "rule__EdgeElement__Group_1__0"
    // InternalElkGraphJson.g:3453:1: rule__EdgeElement__Group_1__0 : rule__EdgeElement__Group_1__0__Impl rule__EdgeElement__Group_1__1 ;
    public final void rule__EdgeElement__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3457:1: ( rule__EdgeElement__Group_1__0__Impl rule__EdgeElement__Group_1__1 )
            // InternalElkGraphJson.g:3458:2: rule__EdgeElement__Group_1__0__Impl rule__EdgeElement__Group_1__1
            {
            pushFollow(FOLLOW_8);
            rule__EdgeElement__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_1__0"


    // $ANTLR start "rule__EdgeElement__Group_1__0__Impl"
    // InternalElkGraphJson.g:3465:1: rule__EdgeElement__Group_1__0__Impl : ( ruleKeySources ) ;
    public final void rule__EdgeElement__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3469:1: ( ( ruleKeySources ) )
            // InternalElkGraphJson.g:3470:1: ( ruleKeySources )
            {
            // InternalElkGraphJson.g:3470:1: ( ruleKeySources )
            // InternalElkGraphJson.g:3471:2: ruleKeySources
            {
             before(grammarAccess.getEdgeElementAccess().getKeySourcesParserRuleCall_1_0()); 
            pushFollow(FOLLOW_2);
            ruleKeySources();

            state._fsp--;

             after(grammarAccess.getEdgeElementAccess().getKeySourcesParserRuleCall_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_1__0__Impl"


    // $ANTLR start "rule__EdgeElement__Group_1__1"
    // InternalElkGraphJson.g:3480:1: rule__EdgeElement__Group_1__1 : rule__EdgeElement__Group_1__1__Impl rule__EdgeElement__Group_1__2 ;
    public final void rule__EdgeElement__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3484:1: ( rule__EdgeElement__Group_1__1__Impl rule__EdgeElement__Group_1__2 )
            // InternalElkGraphJson.g:3485:2: rule__EdgeElement__Group_1__1__Impl rule__EdgeElement__Group_1__2
            {
            pushFollow(FOLLOW_9);
            rule__EdgeElement__Group_1__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_1__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_1__1"


    // $ANTLR start "rule__EdgeElement__Group_1__1__Impl"
    // InternalElkGraphJson.g:3492:1: rule__EdgeElement__Group_1__1__Impl : ( ':' ) ;
    public final void rule__EdgeElement__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3496:1: ( ( ':' ) )
            // InternalElkGraphJson.g:3497:1: ( ':' )
            {
            // InternalElkGraphJson.g:3497:1: ( ':' )
            // InternalElkGraphJson.g:3498:2: ':'
            {
             before(grammarAccess.getEdgeElementAccess().getColonKeyword_1_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getEdgeElementAccess().getColonKeyword_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_1__1__Impl"


    // $ANTLR start "rule__EdgeElement__Group_1__2"
    // InternalElkGraphJson.g:3507:1: rule__EdgeElement__Group_1__2 : rule__EdgeElement__Group_1__2__Impl ;
    public final void rule__EdgeElement__Group_1__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3511:1: ( rule__EdgeElement__Group_1__2__Impl )
            // InternalElkGraphJson.g:3512:2: rule__EdgeElement__Group_1__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_1__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_1__2"


    // $ANTLR start "rule__EdgeElement__Group_1__2__Impl"
    // InternalElkGraphJson.g:3518:1: rule__EdgeElement__Group_1__2__Impl : ( ruleElkEdgeSources ) ;
    public final void rule__EdgeElement__Group_1__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3522:1: ( ( ruleElkEdgeSources ) )
            // InternalElkGraphJson.g:3523:1: ( ruleElkEdgeSources )
            {
            // InternalElkGraphJson.g:3523:1: ( ruleElkEdgeSources )
            // InternalElkGraphJson.g:3524:2: ruleElkEdgeSources
            {
             before(grammarAccess.getEdgeElementAccess().getElkEdgeSourcesParserRuleCall_1_2()); 
            pushFollow(FOLLOW_2);
            ruleElkEdgeSources();

            state._fsp--;

             after(grammarAccess.getEdgeElementAccess().getElkEdgeSourcesParserRuleCall_1_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_1__2__Impl"


    // $ANTLR start "rule__EdgeElement__Group_2__0"
    // InternalElkGraphJson.g:3534:1: rule__EdgeElement__Group_2__0 : rule__EdgeElement__Group_2__0__Impl rule__EdgeElement__Group_2__1 ;
    public final void rule__EdgeElement__Group_2__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3538:1: ( rule__EdgeElement__Group_2__0__Impl rule__EdgeElement__Group_2__1 )
            // InternalElkGraphJson.g:3539:2: rule__EdgeElement__Group_2__0__Impl rule__EdgeElement__Group_2__1
            {
            pushFollow(FOLLOW_8);
            rule__EdgeElement__Group_2__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_2__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_2__0"


    // $ANTLR start "rule__EdgeElement__Group_2__0__Impl"
    // InternalElkGraphJson.g:3546:1: rule__EdgeElement__Group_2__0__Impl : ( ruleKeyTargets ) ;
    public final void rule__EdgeElement__Group_2__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3550:1: ( ( ruleKeyTargets ) )
            // InternalElkGraphJson.g:3551:1: ( ruleKeyTargets )
            {
            // InternalElkGraphJson.g:3551:1: ( ruleKeyTargets )
            // InternalElkGraphJson.g:3552:2: ruleKeyTargets
            {
             before(grammarAccess.getEdgeElementAccess().getKeyTargetsParserRuleCall_2_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyTargets();

            state._fsp--;

             after(grammarAccess.getEdgeElementAccess().getKeyTargetsParserRuleCall_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_2__0__Impl"


    // $ANTLR start "rule__EdgeElement__Group_2__1"
    // InternalElkGraphJson.g:3561:1: rule__EdgeElement__Group_2__1 : rule__EdgeElement__Group_2__1__Impl rule__EdgeElement__Group_2__2 ;
    public final void rule__EdgeElement__Group_2__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3565:1: ( rule__EdgeElement__Group_2__1__Impl rule__EdgeElement__Group_2__2 )
            // InternalElkGraphJson.g:3566:2: rule__EdgeElement__Group_2__1__Impl rule__EdgeElement__Group_2__2
            {
            pushFollow(FOLLOW_9);
            rule__EdgeElement__Group_2__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_2__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_2__1"


    // $ANTLR start "rule__EdgeElement__Group_2__1__Impl"
    // InternalElkGraphJson.g:3573:1: rule__EdgeElement__Group_2__1__Impl : ( ':' ) ;
    public final void rule__EdgeElement__Group_2__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3577:1: ( ( ':' ) )
            // InternalElkGraphJson.g:3578:1: ( ':' )
            {
            // InternalElkGraphJson.g:3578:1: ( ':' )
            // InternalElkGraphJson.g:3579:2: ':'
            {
             before(grammarAccess.getEdgeElementAccess().getColonKeyword_2_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getEdgeElementAccess().getColonKeyword_2_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_2__1__Impl"


    // $ANTLR start "rule__EdgeElement__Group_2__2"
    // InternalElkGraphJson.g:3588:1: rule__EdgeElement__Group_2__2 : rule__EdgeElement__Group_2__2__Impl ;
    public final void rule__EdgeElement__Group_2__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3592:1: ( rule__EdgeElement__Group_2__2__Impl )
            // InternalElkGraphJson.g:3593:2: rule__EdgeElement__Group_2__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_2__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_2__2"


    // $ANTLR start "rule__EdgeElement__Group_2__2__Impl"
    // InternalElkGraphJson.g:3599:1: rule__EdgeElement__Group_2__2__Impl : ( ruleElkEdgeTargets ) ;
    public final void rule__EdgeElement__Group_2__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3603:1: ( ( ruleElkEdgeTargets ) )
            // InternalElkGraphJson.g:3604:1: ( ruleElkEdgeTargets )
            {
            // InternalElkGraphJson.g:3604:1: ( ruleElkEdgeTargets )
            // InternalElkGraphJson.g:3605:2: ruleElkEdgeTargets
            {
             before(grammarAccess.getEdgeElementAccess().getElkEdgeTargetsParserRuleCall_2_2()); 
            pushFollow(FOLLOW_2);
            ruleElkEdgeTargets();

            state._fsp--;

             after(grammarAccess.getEdgeElementAccess().getElkEdgeTargetsParserRuleCall_2_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_2__2__Impl"


    // $ANTLR start "rule__EdgeElement__Group_3__0"
    // InternalElkGraphJson.g:3615:1: rule__EdgeElement__Group_3__0 : rule__EdgeElement__Group_3__0__Impl rule__EdgeElement__Group_3__1 ;
    public final void rule__EdgeElement__Group_3__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3619:1: ( rule__EdgeElement__Group_3__0__Impl rule__EdgeElement__Group_3__1 )
            // InternalElkGraphJson.g:3620:2: rule__EdgeElement__Group_3__0__Impl rule__EdgeElement__Group_3__1
            {
            pushFollow(FOLLOW_8);
            rule__EdgeElement__Group_3__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_3__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_3__0"


    // $ANTLR start "rule__EdgeElement__Group_3__0__Impl"
    // InternalElkGraphJson.g:3627:1: rule__EdgeElement__Group_3__0__Impl : ( ruleKeyLabels ) ;
    public final void rule__EdgeElement__Group_3__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3631:1: ( ( ruleKeyLabels ) )
            // InternalElkGraphJson.g:3632:1: ( ruleKeyLabels )
            {
            // InternalElkGraphJson.g:3632:1: ( ruleKeyLabels )
            // InternalElkGraphJson.g:3633:2: ruleKeyLabels
            {
             before(grammarAccess.getEdgeElementAccess().getKeyLabelsParserRuleCall_3_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyLabels();

            state._fsp--;

             after(grammarAccess.getEdgeElementAccess().getKeyLabelsParserRuleCall_3_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_3__0__Impl"


    // $ANTLR start "rule__EdgeElement__Group_3__1"
    // InternalElkGraphJson.g:3642:1: rule__EdgeElement__Group_3__1 : rule__EdgeElement__Group_3__1__Impl rule__EdgeElement__Group_3__2 ;
    public final void rule__EdgeElement__Group_3__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3646:1: ( rule__EdgeElement__Group_3__1__Impl rule__EdgeElement__Group_3__2 )
            // InternalElkGraphJson.g:3647:2: rule__EdgeElement__Group_3__1__Impl rule__EdgeElement__Group_3__2
            {
            pushFollow(FOLLOW_9);
            rule__EdgeElement__Group_3__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_3__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_3__1"


    // $ANTLR start "rule__EdgeElement__Group_3__1__Impl"
    // InternalElkGraphJson.g:3654:1: rule__EdgeElement__Group_3__1__Impl : ( ':' ) ;
    public final void rule__EdgeElement__Group_3__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3658:1: ( ( ':' ) )
            // InternalElkGraphJson.g:3659:1: ( ':' )
            {
            // InternalElkGraphJson.g:3659:1: ( ':' )
            // InternalElkGraphJson.g:3660:2: ':'
            {
             before(grammarAccess.getEdgeElementAccess().getColonKeyword_3_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getEdgeElementAccess().getColonKeyword_3_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_3__1__Impl"


    // $ANTLR start "rule__EdgeElement__Group_3__2"
    // InternalElkGraphJson.g:3669:1: rule__EdgeElement__Group_3__2 : rule__EdgeElement__Group_3__2__Impl ;
    public final void rule__EdgeElement__Group_3__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3673:1: ( rule__EdgeElement__Group_3__2__Impl )
            // InternalElkGraphJson.g:3674:2: rule__EdgeElement__Group_3__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_3__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_3__2"


    // $ANTLR start "rule__EdgeElement__Group_3__2__Impl"
    // InternalElkGraphJson.g:3680:1: rule__EdgeElement__Group_3__2__Impl : ( ruleElkGraphElementLabels ) ;
    public final void rule__EdgeElement__Group_3__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3684:1: ( ( ruleElkGraphElementLabels ) )
            // InternalElkGraphJson.g:3685:1: ( ruleElkGraphElementLabels )
            {
            // InternalElkGraphJson.g:3685:1: ( ruleElkGraphElementLabels )
            // InternalElkGraphJson.g:3686:2: ruleElkGraphElementLabels
            {
             before(grammarAccess.getEdgeElementAccess().getElkGraphElementLabelsParserRuleCall_3_2()); 
            pushFollow(FOLLOW_2);
            ruleElkGraphElementLabels();

            state._fsp--;

             after(grammarAccess.getEdgeElementAccess().getElkGraphElementLabelsParserRuleCall_3_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_3__2__Impl"


    // $ANTLR start "rule__EdgeElement__Group_4__0"
    // InternalElkGraphJson.g:3696:1: rule__EdgeElement__Group_4__0 : rule__EdgeElement__Group_4__0__Impl rule__EdgeElement__Group_4__1 ;
    public final void rule__EdgeElement__Group_4__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3700:1: ( rule__EdgeElement__Group_4__0__Impl rule__EdgeElement__Group_4__1 )
            // InternalElkGraphJson.g:3701:2: rule__EdgeElement__Group_4__0__Impl rule__EdgeElement__Group_4__1
            {
            pushFollow(FOLLOW_8);
            rule__EdgeElement__Group_4__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_4__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_4__0"


    // $ANTLR start "rule__EdgeElement__Group_4__0__Impl"
    // InternalElkGraphJson.g:3708:1: rule__EdgeElement__Group_4__0__Impl : ( ruleKeyLayoutOptions ) ;
    public final void rule__EdgeElement__Group_4__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3712:1: ( ( ruleKeyLayoutOptions ) )
            // InternalElkGraphJson.g:3713:1: ( ruleKeyLayoutOptions )
            {
            // InternalElkGraphJson.g:3713:1: ( ruleKeyLayoutOptions )
            // InternalElkGraphJson.g:3714:2: ruleKeyLayoutOptions
            {
             before(grammarAccess.getEdgeElementAccess().getKeyLayoutOptionsParserRuleCall_4_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyLayoutOptions();

            state._fsp--;

             after(grammarAccess.getEdgeElementAccess().getKeyLayoutOptionsParserRuleCall_4_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_4__0__Impl"


    // $ANTLR start "rule__EdgeElement__Group_4__1"
    // InternalElkGraphJson.g:3723:1: rule__EdgeElement__Group_4__1 : rule__EdgeElement__Group_4__1__Impl rule__EdgeElement__Group_4__2 ;
    public final void rule__EdgeElement__Group_4__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3727:1: ( rule__EdgeElement__Group_4__1__Impl rule__EdgeElement__Group_4__2 )
            // InternalElkGraphJson.g:3728:2: rule__EdgeElement__Group_4__1__Impl rule__EdgeElement__Group_4__2
            {
            pushFollow(FOLLOW_3);
            rule__EdgeElement__Group_4__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_4__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_4__1"


    // $ANTLR start "rule__EdgeElement__Group_4__1__Impl"
    // InternalElkGraphJson.g:3735:1: rule__EdgeElement__Group_4__1__Impl : ( ':' ) ;
    public final void rule__EdgeElement__Group_4__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3739:1: ( ( ':' ) )
            // InternalElkGraphJson.g:3740:1: ( ':' )
            {
            // InternalElkGraphJson.g:3740:1: ( ':' )
            // InternalElkGraphJson.g:3741:2: ':'
            {
             before(grammarAccess.getEdgeElementAccess().getColonKeyword_4_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getEdgeElementAccess().getColonKeyword_4_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_4__1__Impl"


    // $ANTLR start "rule__EdgeElement__Group_4__2"
    // InternalElkGraphJson.g:3750:1: rule__EdgeElement__Group_4__2 : rule__EdgeElement__Group_4__2__Impl ;
    public final void rule__EdgeElement__Group_4__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3754:1: ( rule__EdgeElement__Group_4__2__Impl )
            // InternalElkGraphJson.g:3755:2: rule__EdgeElement__Group_4__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__EdgeElement__Group_4__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_4__2"


    // $ANTLR start "rule__EdgeElement__Group_4__2__Impl"
    // InternalElkGraphJson.g:3761:1: rule__EdgeElement__Group_4__2__Impl : ( ruleElkGraphElementProperties ) ;
    public final void rule__EdgeElement__Group_4__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3765:1: ( ( ruleElkGraphElementProperties ) )
            // InternalElkGraphJson.g:3766:1: ( ruleElkGraphElementProperties )
            {
            // InternalElkGraphJson.g:3766:1: ( ruleElkGraphElementProperties )
            // InternalElkGraphJson.g:3767:2: ruleElkGraphElementProperties
            {
             before(grammarAccess.getEdgeElementAccess().getElkGraphElementPropertiesParserRuleCall_4_2()); 
            pushFollow(FOLLOW_2);
            ruleElkGraphElementProperties();

            state._fsp--;

             after(grammarAccess.getEdgeElementAccess().getElkGraphElementPropertiesParserRuleCall_4_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__EdgeElement__Group_4__2__Impl"


    // $ANTLR start "rule__ElkEdgeSources__Group__0"
    // InternalElkGraphJson.g:3777:1: rule__ElkEdgeSources__Group__0 : rule__ElkEdgeSources__Group__0__Impl rule__ElkEdgeSources__Group__1 ;
    public final void rule__ElkEdgeSources__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3781:1: ( rule__ElkEdgeSources__Group__0__Impl rule__ElkEdgeSources__Group__1 )
            // InternalElkGraphJson.g:3782:2: rule__ElkEdgeSources__Group__0__Impl rule__ElkEdgeSources__Group__1
            {
            pushFollow(FOLLOW_14);
            rule__ElkEdgeSources__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdgeSources__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group__0"


    // $ANTLR start "rule__ElkEdgeSources__Group__0__Impl"
    // InternalElkGraphJson.g:3789:1: rule__ElkEdgeSources__Group__0__Impl : ( '[' ) ;
    public final void rule__ElkEdgeSources__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3793:1: ( ( '[' ) )
            // InternalElkGraphJson.g:3794:1: ( '[' )
            {
            // InternalElkGraphJson.g:3794:1: ( '[' )
            // InternalElkGraphJson.g:3795:2: '['
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getLeftSquareBracketKeyword_0()); 
            match(input,62,FOLLOW_2); 
             after(grammarAccess.getElkEdgeSourcesAccess().getLeftSquareBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group__0__Impl"


    // $ANTLR start "rule__ElkEdgeSources__Group__1"
    // InternalElkGraphJson.g:3804:1: rule__ElkEdgeSources__Group__1 : rule__ElkEdgeSources__Group__1__Impl rule__ElkEdgeSources__Group__2 ;
    public final void rule__ElkEdgeSources__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3808:1: ( rule__ElkEdgeSources__Group__1__Impl rule__ElkEdgeSources__Group__2 )
            // InternalElkGraphJson.g:3809:2: rule__ElkEdgeSources__Group__1__Impl rule__ElkEdgeSources__Group__2
            {
            pushFollow(FOLLOW_14);
            rule__ElkEdgeSources__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdgeSources__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group__1"


    // $ANTLR start "rule__ElkEdgeSources__Group__1__Impl"
    // InternalElkGraphJson.g:3816:1: rule__ElkEdgeSources__Group__1__Impl : ( ( rule__ElkEdgeSources__Group_1__0 )? ) ;
    public final void rule__ElkEdgeSources__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3820:1: ( ( ( rule__ElkEdgeSources__Group_1__0 )? ) )
            // InternalElkGraphJson.g:3821:1: ( ( rule__ElkEdgeSources__Group_1__0 )? )
            {
            // InternalElkGraphJson.g:3821:1: ( ( rule__ElkEdgeSources__Group_1__0 )? )
            // InternalElkGraphJson.g:3822:2: ( rule__ElkEdgeSources__Group_1__0 )?
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getGroup_1()); 
            // InternalElkGraphJson.g:3823:2: ( rule__ElkEdgeSources__Group_1__0 )?
            int alt36=2;
            int LA36_0 = input.LA(1);

            if ( (LA36_0==RULE_STRING) ) {
                alt36=1;
            }
            switch (alt36) {
                case 1 :
                    // InternalElkGraphJson.g:3823:3: rule__ElkEdgeSources__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ElkEdgeSources__Group_1__0();

                    state._fsp--;


                    }
                    break;

            }

             after(grammarAccess.getElkEdgeSourcesAccess().getGroup_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group__1__Impl"


    // $ANTLR start "rule__ElkEdgeSources__Group__2"
    // InternalElkGraphJson.g:3831:1: rule__ElkEdgeSources__Group__2 : rule__ElkEdgeSources__Group__2__Impl rule__ElkEdgeSources__Group__3 ;
    public final void rule__ElkEdgeSources__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3835:1: ( rule__ElkEdgeSources__Group__2__Impl rule__ElkEdgeSources__Group__3 )
            // InternalElkGraphJson.g:3836:2: rule__ElkEdgeSources__Group__2__Impl rule__ElkEdgeSources__Group__3
            {
            pushFollow(FOLLOW_14);
            rule__ElkEdgeSources__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdgeSources__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group__2"


    // $ANTLR start "rule__ElkEdgeSources__Group__2__Impl"
    // InternalElkGraphJson.g:3843:1: rule__ElkEdgeSources__Group__2__Impl : ( ( ',' )? ) ;
    public final void rule__ElkEdgeSources__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3847:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:3848:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:3848:1: ( ( ',' )? )
            // InternalElkGraphJson.g:3849:2: ( ',' )?
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getCommaKeyword_2()); 
            // InternalElkGraphJson.g:3850:2: ( ',' )?
            int alt37=2;
            int LA37_0 = input.LA(1);

            if ( (LA37_0==59) ) {
                alt37=1;
            }
            switch (alt37) {
                case 1 :
                    // InternalElkGraphJson.g:3850:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getElkEdgeSourcesAccess().getCommaKeyword_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group__2__Impl"


    // $ANTLR start "rule__ElkEdgeSources__Group__3"
    // InternalElkGraphJson.g:3858:1: rule__ElkEdgeSources__Group__3 : rule__ElkEdgeSources__Group__3__Impl ;
    public final void rule__ElkEdgeSources__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3862:1: ( rule__ElkEdgeSources__Group__3__Impl )
            // InternalElkGraphJson.g:3863:2: rule__ElkEdgeSources__Group__3__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeSources__Group__3__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group__3"


    // $ANTLR start "rule__ElkEdgeSources__Group__3__Impl"
    // InternalElkGraphJson.g:3869:1: rule__ElkEdgeSources__Group__3__Impl : ( ']' ) ;
    public final void rule__ElkEdgeSources__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3873:1: ( ( ']' ) )
            // InternalElkGraphJson.g:3874:1: ( ']' )
            {
            // InternalElkGraphJson.g:3874:1: ( ']' )
            // InternalElkGraphJson.g:3875:2: ']'
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getRightSquareBracketKeyword_3()); 
            match(input,63,FOLLOW_2); 
             after(grammarAccess.getElkEdgeSourcesAccess().getRightSquareBracketKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group__3__Impl"


    // $ANTLR start "rule__ElkEdgeSources__Group_1__0"
    // InternalElkGraphJson.g:3885:1: rule__ElkEdgeSources__Group_1__0 : rule__ElkEdgeSources__Group_1__0__Impl rule__ElkEdgeSources__Group_1__1 ;
    public final void rule__ElkEdgeSources__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3889:1: ( rule__ElkEdgeSources__Group_1__0__Impl rule__ElkEdgeSources__Group_1__1 )
            // InternalElkGraphJson.g:3890:2: rule__ElkEdgeSources__Group_1__0__Impl rule__ElkEdgeSources__Group_1__1
            {
            pushFollow(FOLLOW_5);
            rule__ElkEdgeSources__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdgeSources__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group_1__0"


    // $ANTLR start "rule__ElkEdgeSources__Group_1__0__Impl"
    // InternalElkGraphJson.g:3897:1: rule__ElkEdgeSources__Group_1__0__Impl : ( ( rule__ElkEdgeSources__SourcesAssignment_1_0 ) ) ;
    public final void rule__ElkEdgeSources__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3901:1: ( ( ( rule__ElkEdgeSources__SourcesAssignment_1_0 ) ) )
            // InternalElkGraphJson.g:3902:1: ( ( rule__ElkEdgeSources__SourcesAssignment_1_0 ) )
            {
            // InternalElkGraphJson.g:3902:1: ( ( rule__ElkEdgeSources__SourcesAssignment_1_0 ) )
            // InternalElkGraphJson.g:3903:2: ( rule__ElkEdgeSources__SourcesAssignment_1_0 )
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getSourcesAssignment_1_0()); 
            // InternalElkGraphJson.g:3904:2: ( rule__ElkEdgeSources__SourcesAssignment_1_0 )
            // InternalElkGraphJson.g:3904:3: rule__ElkEdgeSources__SourcesAssignment_1_0
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeSources__SourcesAssignment_1_0();

            state._fsp--;


            }

             after(grammarAccess.getElkEdgeSourcesAccess().getSourcesAssignment_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group_1__0__Impl"


    // $ANTLR start "rule__ElkEdgeSources__Group_1__1"
    // InternalElkGraphJson.g:3912:1: rule__ElkEdgeSources__Group_1__1 : rule__ElkEdgeSources__Group_1__1__Impl ;
    public final void rule__ElkEdgeSources__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3916:1: ( rule__ElkEdgeSources__Group_1__1__Impl )
            // InternalElkGraphJson.g:3917:2: rule__ElkEdgeSources__Group_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeSources__Group_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group_1__1"


    // $ANTLR start "rule__ElkEdgeSources__Group_1__1__Impl"
    // InternalElkGraphJson.g:3923:1: rule__ElkEdgeSources__Group_1__1__Impl : ( ( rule__ElkEdgeSources__Group_1_1__0 )* ) ;
    public final void rule__ElkEdgeSources__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3927:1: ( ( ( rule__ElkEdgeSources__Group_1_1__0 )* ) )
            // InternalElkGraphJson.g:3928:1: ( ( rule__ElkEdgeSources__Group_1_1__0 )* )
            {
            // InternalElkGraphJson.g:3928:1: ( ( rule__ElkEdgeSources__Group_1_1__0 )* )
            // InternalElkGraphJson.g:3929:2: ( rule__ElkEdgeSources__Group_1_1__0 )*
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getGroup_1_1()); 
            // InternalElkGraphJson.g:3930:2: ( rule__ElkEdgeSources__Group_1_1__0 )*
            loop38:
            do {
                int alt38=2;
                int LA38_0 = input.LA(1);

                if ( (LA38_0==59) ) {
                    int LA38_1 = input.LA(2);

                    if ( (LA38_1==RULE_STRING) ) {
                        alt38=1;
                    }


                }


                switch (alt38) {
            	case 1 :
                    // InternalElkGraphJson.g:3930:3: rule__ElkEdgeSources__Group_1_1__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__ElkEdgeSources__Group_1_1__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop38;
                }
            } while (true);

             after(grammarAccess.getElkEdgeSourcesAccess().getGroup_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group_1__1__Impl"


    // $ANTLR start "rule__ElkEdgeSources__Group_1_1__0"
    // InternalElkGraphJson.g:3939:1: rule__ElkEdgeSources__Group_1_1__0 : rule__ElkEdgeSources__Group_1_1__0__Impl rule__ElkEdgeSources__Group_1_1__1 ;
    public final void rule__ElkEdgeSources__Group_1_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3943:1: ( rule__ElkEdgeSources__Group_1_1__0__Impl rule__ElkEdgeSources__Group_1_1__1 )
            // InternalElkGraphJson.g:3944:2: rule__ElkEdgeSources__Group_1_1__0__Impl rule__ElkEdgeSources__Group_1_1__1
            {
            pushFollow(FOLLOW_12);
            rule__ElkEdgeSources__Group_1_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdgeSources__Group_1_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group_1_1__0"


    // $ANTLR start "rule__ElkEdgeSources__Group_1_1__0__Impl"
    // InternalElkGraphJson.g:3951:1: rule__ElkEdgeSources__Group_1_1__0__Impl : ( ',' ) ;
    public final void rule__ElkEdgeSources__Group_1_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3955:1: ( ( ',' ) )
            // InternalElkGraphJson.g:3956:1: ( ',' )
            {
            // InternalElkGraphJson.g:3956:1: ( ',' )
            // InternalElkGraphJson.g:3957:2: ','
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getCommaKeyword_1_1_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getElkEdgeSourcesAccess().getCommaKeyword_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group_1_1__0__Impl"


    // $ANTLR start "rule__ElkEdgeSources__Group_1_1__1"
    // InternalElkGraphJson.g:3966:1: rule__ElkEdgeSources__Group_1_1__1 : rule__ElkEdgeSources__Group_1_1__1__Impl ;
    public final void rule__ElkEdgeSources__Group_1_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3970:1: ( rule__ElkEdgeSources__Group_1_1__1__Impl )
            // InternalElkGraphJson.g:3971:2: rule__ElkEdgeSources__Group_1_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeSources__Group_1_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group_1_1__1"


    // $ANTLR start "rule__ElkEdgeSources__Group_1_1__1__Impl"
    // InternalElkGraphJson.g:3977:1: rule__ElkEdgeSources__Group_1_1__1__Impl : ( ( rule__ElkEdgeSources__SourcesAssignment_1_1_1 ) ) ;
    public final void rule__ElkEdgeSources__Group_1_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3981:1: ( ( ( rule__ElkEdgeSources__SourcesAssignment_1_1_1 ) ) )
            // InternalElkGraphJson.g:3982:1: ( ( rule__ElkEdgeSources__SourcesAssignment_1_1_1 ) )
            {
            // InternalElkGraphJson.g:3982:1: ( ( rule__ElkEdgeSources__SourcesAssignment_1_1_1 ) )
            // InternalElkGraphJson.g:3983:2: ( rule__ElkEdgeSources__SourcesAssignment_1_1_1 )
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getSourcesAssignment_1_1_1()); 
            // InternalElkGraphJson.g:3984:2: ( rule__ElkEdgeSources__SourcesAssignment_1_1_1 )
            // InternalElkGraphJson.g:3984:3: rule__ElkEdgeSources__SourcesAssignment_1_1_1
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeSources__SourcesAssignment_1_1_1();

            state._fsp--;


            }

             after(grammarAccess.getElkEdgeSourcesAccess().getSourcesAssignment_1_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__Group_1_1__1__Impl"


    // $ANTLR start "rule__ElkEdgeTargets__Group__0"
    // InternalElkGraphJson.g:3993:1: rule__ElkEdgeTargets__Group__0 : rule__ElkEdgeTargets__Group__0__Impl rule__ElkEdgeTargets__Group__1 ;
    public final void rule__ElkEdgeTargets__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:3997:1: ( rule__ElkEdgeTargets__Group__0__Impl rule__ElkEdgeTargets__Group__1 )
            // InternalElkGraphJson.g:3998:2: rule__ElkEdgeTargets__Group__0__Impl rule__ElkEdgeTargets__Group__1
            {
            pushFollow(FOLLOW_14);
            rule__ElkEdgeTargets__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdgeTargets__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group__0"


    // $ANTLR start "rule__ElkEdgeTargets__Group__0__Impl"
    // InternalElkGraphJson.g:4005:1: rule__ElkEdgeTargets__Group__0__Impl : ( '[' ) ;
    public final void rule__ElkEdgeTargets__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4009:1: ( ( '[' ) )
            // InternalElkGraphJson.g:4010:1: ( '[' )
            {
            // InternalElkGraphJson.g:4010:1: ( '[' )
            // InternalElkGraphJson.g:4011:2: '['
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getLeftSquareBracketKeyword_0()); 
            match(input,62,FOLLOW_2); 
             after(grammarAccess.getElkEdgeTargetsAccess().getLeftSquareBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group__0__Impl"


    // $ANTLR start "rule__ElkEdgeTargets__Group__1"
    // InternalElkGraphJson.g:4020:1: rule__ElkEdgeTargets__Group__1 : rule__ElkEdgeTargets__Group__1__Impl rule__ElkEdgeTargets__Group__2 ;
    public final void rule__ElkEdgeTargets__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4024:1: ( rule__ElkEdgeTargets__Group__1__Impl rule__ElkEdgeTargets__Group__2 )
            // InternalElkGraphJson.g:4025:2: rule__ElkEdgeTargets__Group__1__Impl rule__ElkEdgeTargets__Group__2
            {
            pushFollow(FOLLOW_14);
            rule__ElkEdgeTargets__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdgeTargets__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group__1"


    // $ANTLR start "rule__ElkEdgeTargets__Group__1__Impl"
    // InternalElkGraphJson.g:4032:1: rule__ElkEdgeTargets__Group__1__Impl : ( ( rule__ElkEdgeTargets__Group_1__0 )? ) ;
    public final void rule__ElkEdgeTargets__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4036:1: ( ( ( rule__ElkEdgeTargets__Group_1__0 )? ) )
            // InternalElkGraphJson.g:4037:1: ( ( rule__ElkEdgeTargets__Group_1__0 )? )
            {
            // InternalElkGraphJson.g:4037:1: ( ( rule__ElkEdgeTargets__Group_1__0 )? )
            // InternalElkGraphJson.g:4038:2: ( rule__ElkEdgeTargets__Group_1__0 )?
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getGroup_1()); 
            // InternalElkGraphJson.g:4039:2: ( rule__ElkEdgeTargets__Group_1__0 )?
            int alt39=2;
            int LA39_0 = input.LA(1);

            if ( (LA39_0==RULE_STRING) ) {
                alt39=1;
            }
            switch (alt39) {
                case 1 :
                    // InternalElkGraphJson.g:4039:3: rule__ElkEdgeTargets__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ElkEdgeTargets__Group_1__0();

                    state._fsp--;


                    }
                    break;

            }

             after(grammarAccess.getElkEdgeTargetsAccess().getGroup_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group__1__Impl"


    // $ANTLR start "rule__ElkEdgeTargets__Group__2"
    // InternalElkGraphJson.g:4047:1: rule__ElkEdgeTargets__Group__2 : rule__ElkEdgeTargets__Group__2__Impl rule__ElkEdgeTargets__Group__3 ;
    public final void rule__ElkEdgeTargets__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4051:1: ( rule__ElkEdgeTargets__Group__2__Impl rule__ElkEdgeTargets__Group__3 )
            // InternalElkGraphJson.g:4052:2: rule__ElkEdgeTargets__Group__2__Impl rule__ElkEdgeTargets__Group__3
            {
            pushFollow(FOLLOW_14);
            rule__ElkEdgeTargets__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdgeTargets__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group__2"


    // $ANTLR start "rule__ElkEdgeTargets__Group__2__Impl"
    // InternalElkGraphJson.g:4059:1: rule__ElkEdgeTargets__Group__2__Impl : ( ( ',' )? ) ;
    public final void rule__ElkEdgeTargets__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4063:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:4064:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:4064:1: ( ( ',' )? )
            // InternalElkGraphJson.g:4065:2: ( ',' )?
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getCommaKeyword_2()); 
            // InternalElkGraphJson.g:4066:2: ( ',' )?
            int alt40=2;
            int LA40_0 = input.LA(1);

            if ( (LA40_0==59) ) {
                alt40=1;
            }
            switch (alt40) {
                case 1 :
                    // InternalElkGraphJson.g:4066:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getElkEdgeTargetsAccess().getCommaKeyword_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group__2__Impl"


    // $ANTLR start "rule__ElkEdgeTargets__Group__3"
    // InternalElkGraphJson.g:4074:1: rule__ElkEdgeTargets__Group__3 : rule__ElkEdgeTargets__Group__3__Impl ;
    public final void rule__ElkEdgeTargets__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4078:1: ( rule__ElkEdgeTargets__Group__3__Impl )
            // InternalElkGraphJson.g:4079:2: rule__ElkEdgeTargets__Group__3__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeTargets__Group__3__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group__3"


    // $ANTLR start "rule__ElkEdgeTargets__Group__3__Impl"
    // InternalElkGraphJson.g:4085:1: rule__ElkEdgeTargets__Group__3__Impl : ( ']' ) ;
    public final void rule__ElkEdgeTargets__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4089:1: ( ( ']' ) )
            // InternalElkGraphJson.g:4090:1: ( ']' )
            {
            // InternalElkGraphJson.g:4090:1: ( ']' )
            // InternalElkGraphJson.g:4091:2: ']'
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getRightSquareBracketKeyword_3()); 
            match(input,63,FOLLOW_2); 
             after(grammarAccess.getElkEdgeTargetsAccess().getRightSquareBracketKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group__3__Impl"


    // $ANTLR start "rule__ElkEdgeTargets__Group_1__0"
    // InternalElkGraphJson.g:4101:1: rule__ElkEdgeTargets__Group_1__0 : rule__ElkEdgeTargets__Group_1__0__Impl rule__ElkEdgeTargets__Group_1__1 ;
    public final void rule__ElkEdgeTargets__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4105:1: ( rule__ElkEdgeTargets__Group_1__0__Impl rule__ElkEdgeTargets__Group_1__1 )
            // InternalElkGraphJson.g:4106:2: rule__ElkEdgeTargets__Group_1__0__Impl rule__ElkEdgeTargets__Group_1__1
            {
            pushFollow(FOLLOW_5);
            rule__ElkEdgeTargets__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdgeTargets__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group_1__0"


    // $ANTLR start "rule__ElkEdgeTargets__Group_1__0__Impl"
    // InternalElkGraphJson.g:4113:1: rule__ElkEdgeTargets__Group_1__0__Impl : ( ( rule__ElkEdgeTargets__TargetsAssignment_1_0 ) ) ;
    public final void rule__ElkEdgeTargets__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4117:1: ( ( ( rule__ElkEdgeTargets__TargetsAssignment_1_0 ) ) )
            // InternalElkGraphJson.g:4118:1: ( ( rule__ElkEdgeTargets__TargetsAssignment_1_0 ) )
            {
            // InternalElkGraphJson.g:4118:1: ( ( rule__ElkEdgeTargets__TargetsAssignment_1_0 ) )
            // InternalElkGraphJson.g:4119:2: ( rule__ElkEdgeTargets__TargetsAssignment_1_0 )
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getTargetsAssignment_1_0()); 
            // InternalElkGraphJson.g:4120:2: ( rule__ElkEdgeTargets__TargetsAssignment_1_0 )
            // InternalElkGraphJson.g:4120:3: rule__ElkEdgeTargets__TargetsAssignment_1_0
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeTargets__TargetsAssignment_1_0();

            state._fsp--;


            }

             after(grammarAccess.getElkEdgeTargetsAccess().getTargetsAssignment_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group_1__0__Impl"


    // $ANTLR start "rule__ElkEdgeTargets__Group_1__1"
    // InternalElkGraphJson.g:4128:1: rule__ElkEdgeTargets__Group_1__1 : rule__ElkEdgeTargets__Group_1__1__Impl ;
    public final void rule__ElkEdgeTargets__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4132:1: ( rule__ElkEdgeTargets__Group_1__1__Impl )
            // InternalElkGraphJson.g:4133:2: rule__ElkEdgeTargets__Group_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeTargets__Group_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group_1__1"


    // $ANTLR start "rule__ElkEdgeTargets__Group_1__1__Impl"
    // InternalElkGraphJson.g:4139:1: rule__ElkEdgeTargets__Group_1__1__Impl : ( ( rule__ElkEdgeTargets__Group_1_1__0 )* ) ;
    public final void rule__ElkEdgeTargets__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4143:1: ( ( ( rule__ElkEdgeTargets__Group_1_1__0 )* ) )
            // InternalElkGraphJson.g:4144:1: ( ( rule__ElkEdgeTargets__Group_1_1__0 )* )
            {
            // InternalElkGraphJson.g:4144:1: ( ( rule__ElkEdgeTargets__Group_1_1__0 )* )
            // InternalElkGraphJson.g:4145:2: ( rule__ElkEdgeTargets__Group_1_1__0 )*
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getGroup_1_1()); 
            // InternalElkGraphJson.g:4146:2: ( rule__ElkEdgeTargets__Group_1_1__0 )*
            loop41:
            do {
                int alt41=2;
                int LA41_0 = input.LA(1);

                if ( (LA41_0==59) ) {
                    int LA41_1 = input.LA(2);

                    if ( (LA41_1==RULE_STRING) ) {
                        alt41=1;
                    }


                }


                switch (alt41) {
            	case 1 :
                    // InternalElkGraphJson.g:4146:3: rule__ElkEdgeTargets__Group_1_1__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__ElkEdgeTargets__Group_1_1__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop41;
                }
            } while (true);

             after(grammarAccess.getElkEdgeTargetsAccess().getGroup_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group_1__1__Impl"


    // $ANTLR start "rule__ElkEdgeTargets__Group_1_1__0"
    // InternalElkGraphJson.g:4155:1: rule__ElkEdgeTargets__Group_1_1__0 : rule__ElkEdgeTargets__Group_1_1__0__Impl rule__ElkEdgeTargets__Group_1_1__1 ;
    public final void rule__ElkEdgeTargets__Group_1_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4159:1: ( rule__ElkEdgeTargets__Group_1_1__0__Impl rule__ElkEdgeTargets__Group_1_1__1 )
            // InternalElkGraphJson.g:4160:2: rule__ElkEdgeTargets__Group_1_1__0__Impl rule__ElkEdgeTargets__Group_1_1__1
            {
            pushFollow(FOLLOW_12);
            rule__ElkEdgeTargets__Group_1_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkEdgeTargets__Group_1_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group_1_1__0"


    // $ANTLR start "rule__ElkEdgeTargets__Group_1_1__0__Impl"
    // InternalElkGraphJson.g:4167:1: rule__ElkEdgeTargets__Group_1_1__0__Impl : ( ',' ) ;
    public final void rule__ElkEdgeTargets__Group_1_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4171:1: ( ( ',' ) )
            // InternalElkGraphJson.g:4172:1: ( ',' )
            {
            // InternalElkGraphJson.g:4172:1: ( ',' )
            // InternalElkGraphJson.g:4173:2: ','
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getCommaKeyword_1_1_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getElkEdgeTargetsAccess().getCommaKeyword_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group_1_1__0__Impl"


    // $ANTLR start "rule__ElkEdgeTargets__Group_1_1__1"
    // InternalElkGraphJson.g:4182:1: rule__ElkEdgeTargets__Group_1_1__1 : rule__ElkEdgeTargets__Group_1_1__1__Impl ;
    public final void rule__ElkEdgeTargets__Group_1_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4186:1: ( rule__ElkEdgeTargets__Group_1_1__1__Impl )
            // InternalElkGraphJson.g:4187:2: rule__ElkEdgeTargets__Group_1_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeTargets__Group_1_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group_1_1__1"


    // $ANTLR start "rule__ElkEdgeTargets__Group_1_1__1__Impl"
    // InternalElkGraphJson.g:4193:1: rule__ElkEdgeTargets__Group_1_1__1__Impl : ( ( rule__ElkEdgeTargets__TargetsAssignment_1_1_1 ) ) ;
    public final void rule__ElkEdgeTargets__Group_1_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4197:1: ( ( ( rule__ElkEdgeTargets__TargetsAssignment_1_1_1 ) ) )
            // InternalElkGraphJson.g:4198:1: ( ( rule__ElkEdgeTargets__TargetsAssignment_1_1_1 ) )
            {
            // InternalElkGraphJson.g:4198:1: ( ( rule__ElkEdgeTargets__TargetsAssignment_1_1_1 ) )
            // InternalElkGraphJson.g:4199:2: ( rule__ElkEdgeTargets__TargetsAssignment_1_1_1 )
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getTargetsAssignment_1_1_1()); 
            // InternalElkGraphJson.g:4200:2: ( rule__ElkEdgeTargets__TargetsAssignment_1_1_1 )
            // InternalElkGraphJson.g:4200:3: rule__ElkEdgeTargets__TargetsAssignment_1_1_1
            {
            pushFollow(FOLLOW_2);
            rule__ElkEdgeTargets__TargetsAssignment_1_1_1();

            state._fsp--;


            }

             after(grammarAccess.getElkEdgeTargetsAccess().getTargetsAssignment_1_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__Group_1_1__1__Impl"


    // $ANTLR start "rule__ElkId__Group__0"
    // InternalElkGraphJson.g:4209:1: rule__ElkId__Group__0 : rule__ElkId__Group__0__Impl rule__ElkId__Group__1 ;
    public final void rule__ElkId__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4213:1: ( rule__ElkId__Group__0__Impl rule__ElkId__Group__1 )
            // InternalElkGraphJson.g:4214:2: rule__ElkId__Group__0__Impl rule__ElkId__Group__1
            {
            pushFollow(FOLLOW_8);
            rule__ElkId__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkId__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkId__Group__0"


    // $ANTLR start "rule__ElkId__Group__0__Impl"
    // InternalElkGraphJson.g:4221:1: rule__ElkId__Group__0__Impl : ( ruleKeyId ) ;
    public final void rule__ElkId__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4225:1: ( ( ruleKeyId ) )
            // InternalElkGraphJson.g:4226:1: ( ruleKeyId )
            {
            // InternalElkGraphJson.g:4226:1: ( ruleKeyId )
            // InternalElkGraphJson.g:4227:2: ruleKeyId
            {
             before(grammarAccess.getElkIdAccess().getKeyIdParserRuleCall_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyId();

            state._fsp--;

             after(grammarAccess.getElkIdAccess().getKeyIdParserRuleCall_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkId__Group__0__Impl"


    // $ANTLR start "rule__ElkId__Group__1"
    // InternalElkGraphJson.g:4236:1: rule__ElkId__Group__1 : rule__ElkId__Group__1__Impl rule__ElkId__Group__2 ;
    public final void rule__ElkId__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4240:1: ( rule__ElkId__Group__1__Impl rule__ElkId__Group__2 )
            // InternalElkGraphJson.g:4241:2: rule__ElkId__Group__1__Impl rule__ElkId__Group__2
            {
            pushFollow(FOLLOW_12);
            rule__ElkId__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkId__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkId__Group__1"


    // $ANTLR start "rule__ElkId__Group__1__Impl"
    // InternalElkGraphJson.g:4248:1: rule__ElkId__Group__1__Impl : ( ':' ) ;
    public final void rule__ElkId__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4252:1: ( ( ':' ) )
            // InternalElkGraphJson.g:4253:1: ( ':' )
            {
            // InternalElkGraphJson.g:4253:1: ( ':' )
            // InternalElkGraphJson.g:4254:2: ':'
            {
             before(grammarAccess.getElkIdAccess().getColonKeyword_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getElkIdAccess().getColonKeyword_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkId__Group__1__Impl"


    // $ANTLR start "rule__ElkId__Group__2"
    // InternalElkGraphJson.g:4263:1: rule__ElkId__Group__2 : rule__ElkId__Group__2__Impl ;
    public final void rule__ElkId__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4267:1: ( rule__ElkId__Group__2__Impl )
            // InternalElkGraphJson.g:4268:2: rule__ElkId__Group__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkId__Group__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkId__Group__2"


    // $ANTLR start "rule__ElkId__Group__2__Impl"
    // InternalElkGraphJson.g:4274:1: rule__ElkId__Group__2__Impl : ( ( rule__ElkId__IdentifierAssignment_2 ) ) ;
    public final void rule__ElkId__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4278:1: ( ( ( rule__ElkId__IdentifierAssignment_2 ) ) )
            // InternalElkGraphJson.g:4279:1: ( ( rule__ElkId__IdentifierAssignment_2 ) )
            {
            // InternalElkGraphJson.g:4279:1: ( ( rule__ElkId__IdentifierAssignment_2 ) )
            // InternalElkGraphJson.g:4280:2: ( rule__ElkId__IdentifierAssignment_2 )
            {
             before(grammarAccess.getElkIdAccess().getIdentifierAssignment_2()); 
            // InternalElkGraphJson.g:4281:2: ( rule__ElkId__IdentifierAssignment_2 )
            // InternalElkGraphJson.g:4281:3: rule__ElkId__IdentifierAssignment_2
            {
            pushFollow(FOLLOW_2);
            rule__ElkId__IdentifierAssignment_2();

            state._fsp--;


            }

             after(grammarAccess.getElkIdAccess().getIdentifierAssignment_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkId__Group__2__Impl"


    // $ANTLR start "rule__ElkNodeChildren__Group__0"
    // InternalElkGraphJson.g:4290:1: rule__ElkNodeChildren__Group__0 : rule__ElkNodeChildren__Group__0__Impl rule__ElkNodeChildren__Group__1 ;
    public final void rule__ElkNodeChildren__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4294:1: ( rule__ElkNodeChildren__Group__0__Impl rule__ElkNodeChildren__Group__1 )
            // InternalElkGraphJson.g:4295:2: rule__ElkNodeChildren__Group__0__Impl rule__ElkNodeChildren__Group__1
            {
            pushFollow(FOLLOW_15);
            rule__ElkNodeChildren__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodeChildren__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group__0"


    // $ANTLR start "rule__ElkNodeChildren__Group__0__Impl"
    // InternalElkGraphJson.g:4302:1: rule__ElkNodeChildren__Group__0__Impl : ( '[' ) ;
    public final void rule__ElkNodeChildren__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4306:1: ( ( '[' ) )
            // InternalElkGraphJson.g:4307:1: ( '[' )
            {
            // InternalElkGraphJson.g:4307:1: ( '[' )
            // InternalElkGraphJson.g:4308:2: '['
            {
             before(grammarAccess.getElkNodeChildrenAccess().getLeftSquareBracketKeyword_0()); 
            match(input,62,FOLLOW_2); 
             after(grammarAccess.getElkNodeChildrenAccess().getLeftSquareBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group__0__Impl"


    // $ANTLR start "rule__ElkNodeChildren__Group__1"
    // InternalElkGraphJson.g:4317:1: rule__ElkNodeChildren__Group__1 : rule__ElkNodeChildren__Group__1__Impl rule__ElkNodeChildren__Group__2 ;
    public final void rule__ElkNodeChildren__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4321:1: ( rule__ElkNodeChildren__Group__1__Impl rule__ElkNodeChildren__Group__2 )
            // InternalElkGraphJson.g:4322:2: rule__ElkNodeChildren__Group__1__Impl rule__ElkNodeChildren__Group__2
            {
            pushFollow(FOLLOW_15);
            rule__ElkNodeChildren__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodeChildren__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group__1"


    // $ANTLR start "rule__ElkNodeChildren__Group__1__Impl"
    // InternalElkGraphJson.g:4329:1: rule__ElkNodeChildren__Group__1__Impl : ( ( rule__ElkNodeChildren__Group_1__0 )? ) ;
    public final void rule__ElkNodeChildren__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4333:1: ( ( ( rule__ElkNodeChildren__Group_1__0 )? ) )
            // InternalElkGraphJson.g:4334:1: ( ( rule__ElkNodeChildren__Group_1__0 )? )
            {
            // InternalElkGraphJson.g:4334:1: ( ( rule__ElkNodeChildren__Group_1__0 )? )
            // InternalElkGraphJson.g:4335:2: ( rule__ElkNodeChildren__Group_1__0 )?
            {
             before(grammarAccess.getElkNodeChildrenAccess().getGroup_1()); 
            // InternalElkGraphJson.g:4336:2: ( rule__ElkNodeChildren__Group_1__0 )?
            int alt42=2;
            int LA42_0 = input.LA(1);

            if ( (LA42_0==58) ) {
                alt42=1;
            }
            switch (alt42) {
                case 1 :
                    // InternalElkGraphJson.g:4336:3: rule__ElkNodeChildren__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ElkNodeChildren__Group_1__0();

                    state._fsp--;


                    }
                    break;

            }

             after(grammarAccess.getElkNodeChildrenAccess().getGroup_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group__1__Impl"


    // $ANTLR start "rule__ElkNodeChildren__Group__2"
    // InternalElkGraphJson.g:4344:1: rule__ElkNodeChildren__Group__2 : rule__ElkNodeChildren__Group__2__Impl rule__ElkNodeChildren__Group__3 ;
    public final void rule__ElkNodeChildren__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4348:1: ( rule__ElkNodeChildren__Group__2__Impl rule__ElkNodeChildren__Group__3 )
            // InternalElkGraphJson.g:4349:2: rule__ElkNodeChildren__Group__2__Impl rule__ElkNodeChildren__Group__3
            {
            pushFollow(FOLLOW_15);
            rule__ElkNodeChildren__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodeChildren__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group__2"


    // $ANTLR start "rule__ElkNodeChildren__Group__2__Impl"
    // InternalElkGraphJson.g:4356:1: rule__ElkNodeChildren__Group__2__Impl : ( ( ',' )? ) ;
    public final void rule__ElkNodeChildren__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4360:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:4361:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:4361:1: ( ( ',' )? )
            // InternalElkGraphJson.g:4362:2: ( ',' )?
            {
             before(grammarAccess.getElkNodeChildrenAccess().getCommaKeyword_2()); 
            // InternalElkGraphJson.g:4363:2: ( ',' )?
            int alt43=2;
            int LA43_0 = input.LA(1);

            if ( (LA43_0==59) ) {
                alt43=1;
            }
            switch (alt43) {
                case 1 :
                    // InternalElkGraphJson.g:4363:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getElkNodeChildrenAccess().getCommaKeyword_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group__2__Impl"


    // $ANTLR start "rule__ElkNodeChildren__Group__3"
    // InternalElkGraphJson.g:4371:1: rule__ElkNodeChildren__Group__3 : rule__ElkNodeChildren__Group__3__Impl ;
    public final void rule__ElkNodeChildren__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4375:1: ( rule__ElkNodeChildren__Group__3__Impl )
            // InternalElkGraphJson.g:4376:2: rule__ElkNodeChildren__Group__3__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeChildren__Group__3__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group__3"


    // $ANTLR start "rule__ElkNodeChildren__Group__3__Impl"
    // InternalElkGraphJson.g:4382:1: rule__ElkNodeChildren__Group__3__Impl : ( ']' ) ;
    public final void rule__ElkNodeChildren__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4386:1: ( ( ']' ) )
            // InternalElkGraphJson.g:4387:1: ( ']' )
            {
            // InternalElkGraphJson.g:4387:1: ( ']' )
            // InternalElkGraphJson.g:4388:2: ']'
            {
             before(grammarAccess.getElkNodeChildrenAccess().getRightSquareBracketKeyword_3()); 
            match(input,63,FOLLOW_2); 
             after(grammarAccess.getElkNodeChildrenAccess().getRightSquareBracketKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group__3__Impl"


    // $ANTLR start "rule__ElkNodeChildren__Group_1__0"
    // InternalElkGraphJson.g:4398:1: rule__ElkNodeChildren__Group_1__0 : rule__ElkNodeChildren__Group_1__0__Impl rule__ElkNodeChildren__Group_1__1 ;
    public final void rule__ElkNodeChildren__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4402:1: ( rule__ElkNodeChildren__Group_1__0__Impl rule__ElkNodeChildren__Group_1__1 )
            // InternalElkGraphJson.g:4403:2: rule__ElkNodeChildren__Group_1__0__Impl rule__ElkNodeChildren__Group_1__1
            {
            pushFollow(FOLLOW_5);
            rule__ElkNodeChildren__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodeChildren__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group_1__0"


    // $ANTLR start "rule__ElkNodeChildren__Group_1__0__Impl"
    // InternalElkGraphJson.g:4410:1: rule__ElkNodeChildren__Group_1__0__Impl : ( ( rule__ElkNodeChildren__ChildrenAssignment_1_0 ) ) ;
    public final void rule__ElkNodeChildren__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4414:1: ( ( ( rule__ElkNodeChildren__ChildrenAssignment_1_0 ) ) )
            // InternalElkGraphJson.g:4415:1: ( ( rule__ElkNodeChildren__ChildrenAssignment_1_0 ) )
            {
            // InternalElkGraphJson.g:4415:1: ( ( rule__ElkNodeChildren__ChildrenAssignment_1_0 ) )
            // InternalElkGraphJson.g:4416:2: ( rule__ElkNodeChildren__ChildrenAssignment_1_0 )
            {
             before(grammarAccess.getElkNodeChildrenAccess().getChildrenAssignment_1_0()); 
            // InternalElkGraphJson.g:4417:2: ( rule__ElkNodeChildren__ChildrenAssignment_1_0 )
            // InternalElkGraphJson.g:4417:3: rule__ElkNodeChildren__ChildrenAssignment_1_0
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeChildren__ChildrenAssignment_1_0();

            state._fsp--;


            }

             after(grammarAccess.getElkNodeChildrenAccess().getChildrenAssignment_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group_1__0__Impl"


    // $ANTLR start "rule__ElkNodeChildren__Group_1__1"
    // InternalElkGraphJson.g:4425:1: rule__ElkNodeChildren__Group_1__1 : rule__ElkNodeChildren__Group_1__1__Impl ;
    public final void rule__ElkNodeChildren__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4429:1: ( rule__ElkNodeChildren__Group_1__1__Impl )
            // InternalElkGraphJson.g:4430:2: rule__ElkNodeChildren__Group_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeChildren__Group_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group_1__1"


    // $ANTLR start "rule__ElkNodeChildren__Group_1__1__Impl"
    // InternalElkGraphJson.g:4436:1: rule__ElkNodeChildren__Group_1__1__Impl : ( ( rule__ElkNodeChildren__Group_1_1__0 )* ) ;
    public final void rule__ElkNodeChildren__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4440:1: ( ( ( rule__ElkNodeChildren__Group_1_1__0 )* ) )
            // InternalElkGraphJson.g:4441:1: ( ( rule__ElkNodeChildren__Group_1_1__0 )* )
            {
            // InternalElkGraphJson.g:4441:1: ( ( rule__ElkNodeChildren__Group_1_1__0 )* )
            // InternalElkGraphJson.g:4442:2: ( rule__ElkNodeChildren__Group_1_1__0 )*
            {
             before(grammarAccess.getElkNodeChildrenAccess().getGroup_1_1()); 
            // InternalElkGraphJson.g:4443:2: ( rule__ElkNodeChildren__Group_1_1__0 )*
            loop44:
            do {
                int alt44=2;
                int LA44_0 = input.LA(1);

                if ( (LA44_0==59) ) {
                    int LA44_1 = input.LA(2);

                    if ( (LA44_1==58) ) {
                        alt44=1;
                    }


                }


                switch (alt44) {
            	case 1 :
                    // InternalElkGraphJson.g:4443:3: rule__ElkNodeChildren__Group_1_1__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__ElkNodeChildren__Group_1_1__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop44;
                }
            } while (true);

             after(grammarAccess.getElkNodeChildrenAccess().getGroup_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group_1__1__Impl"


    // $ANTLR start "rule__ElkNodeChildren__Group_1_1__0"
    // InternalElkGraphJson.g:4452:1: rule__ElkNodeChildren__Group_1_1__0 : rule__ElkNodeChildren__Group_1_1__0__Impl rule__ElkNodeChildren__Group_1_1__1 ;
    public final void rule__ElkNodeChildren__Group_1_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4456:1: ( rule__ElkNodeChildren__Group_1_1__0__Impl rule__ElkNodeChildren__Group_1_1__1 )
            // InternalElkGraphJson.g:4457:2: rule__ElkNodeChildren__Group_1_1__0__Impl rule__ElkNodeChildren__Group_1_1__1
            {
            pushFollow(FOLLOW_3);
            rule__ElkNodeChildren__Group_1_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodeChildren__Group_1_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group_1_1__0"


    // $ANTLR start "rule__ElkNodeChildren__Group_1_1__0__Impl"
    // InternalElkGraphJson.g:4464:1: rule__ElkNodeChildren__Group_1_1__0__Impl : ( ',' ) ;
    public final void rule__ElkNodeChildren__Group_1_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4468:1: ( ( ',' ) )
            // InternalElkGraphJson.g:4469:1: ( ',' )
            {
            // InternalElkGraphJson.g:4469:1: ( ',' )
            // InternalElkGraphJson.g:4470:2: ','
            {
             before(grammarAccess.getElkNodeChildrenAccess().getCommaKeyword_1_1_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getElkNodeChildrenAccess().getCommaKeyword_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group_1_1__0__Impl"


    // $ANTLR start "rule__ElkNodeChildren__Group_1_1__1"
    // InternalElkGraphJson.g:4479:1: rule__ElkNodeChildren__Group_1_1__1 : rule__ElkNodeChildren__Group_1_1__1__Impl ;
    public final void rule__ElkNodeChildren__Group_1_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4483:1: ( rule__ElkNodeChildren__Group_1_1__1__Impl )
            // InternalElkGraphJson.g:4484:2: rule__ElkNodeChildren__Group_1_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeChildren__Group_1_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group_1_1__1"


    // $ANTLR start "rule__ElkNodeChildren__Group_1_1__1__Impl"
    // InternalElkGraphJson.g:4490:1: rule__ElkNodeChildren__Group_1_1__1__Impl : ( ( rule__ElkNodeChildren__ChildrenAssignment_1_1_1 ) ) ;
    public final void rule__ElkNodeChildren__Group_1_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4494:1: ( ( ( rule__ElkNodeChildren__ChildrenAssignment_1_1_1 ) ) )
            // InternalElkGraphJson.g:4495:1: ( ( rule__ElkNodeChildren__ChildrenAssignment_1_1_1 ) )
            {
            // InternalElkGraphJson.g:4495:1: ( ( rule__ElkNodeChildren__ChildrenAssignment_1_1_1 ) )
            // InternalElkGraphJson.g:4496:2: ( rule__ElkNodeChildren__ChildrenAssignment_1_1_1 )
            {
             before(grammarAccess.getElkNodeChildrenAccess().getChildrenAssignment_1_1_1()); 
            // InternalElkGraphJson.g:4497:2: ( rule__ElkNodeChildren__ChildrenAssignment_1_1_1 )
            // InternalElkGraphJson.g:4497:3: rule__ElkNodeChildren__ChildrenAssignment_1_1_1
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeChildren__ChildrenAssignment_1_1_1();

            state._fsp--;


            }

             after(grammarAccess.getElkNodeChildrenAccess().getChildrenAssignment_1_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__Group_1_1__1__Impl"


    // $ANTLR start "rule__ElkNodePorts__Group__0"
    // InternalElkGraphJson.g:4506:1: rule__ElkNodePorts__Group__0 : rule__ElkNodePorts__Group__0__Impl rule__ElkNodePorts__Group__1 ;
    public final void rule__ElkNodePorts__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4510:1: ( rule__ElkNodePorts__Group__0__Impl rule__ElkNodePorts__Group__1 )
            // InternalElkGraphJson.g:4511:2: rule__ElkNodePorts__Group__0__Impl rule__ElkNodePorts__Group__1
            {
            pushFollow(FOLLOW_15);
            rule__ElkNodePorts__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodePorts__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group__0"


    // $ANTLR start "rule__ElkNodePorts__Group__0__Impl"
    // InternalElkGraphJson.g:4518:1: rule__ElkNodePorts__Group__0__Impl : ( '[' ) ;
    public final void rule__ElkNodePorts__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4522:1: ( ( '[' ) )
            // InternalElkGraphJson.g:4523:1: ( '[' )
            {
            // InternalElkGraphJson.g:4523:1: ( '[' )
            // InternalElkGraphJson.g:4524:2: '['
            {
             before(grammarAccess.getElkNodePortsAccess().getLeftSquareBracketKeyword_0()); 
            match(input,62,FOLLOW_2); 
             after(grammarAccess.getElkNodePortsAccess().getLeftSquareBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group__0__Impl"


    // $ANTLR start "rule__ElkNodePorts__Group__1"
    // InternalElkGraphJson.g:4533:1: rule__ElkNodePorts__Group__1 : rule__ElkNodePorts__Group__1__Impl rule__ElkNodePorts__Group__2 ;
    public final void rule__ElkNodePorts__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4537:1: ( rule__ElkNodePorts__Group__1__Impl rule__ElkNodePorts__Group__2 )
            // InternalElkGraphJson.g:4538:2: rule__ElkNodePorts__Group__1__Impl rule__ElkNodePorts__Group__2
            {
            pushFollow(FOLLOW_15);
            rule__ElkNodePorts__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodePorts__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group__1"


    // $ANTLR start "rule__ElkNodePorts__Group__1__Impl"
    // InternalElkGraphJson.g:4545:1: rule__ElkNodePorts__Group__1__Impl : ( ( rule__ElkNodePorts__Group_1__0 )? ) ;
    public final void rule__ElkNodePorts__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4549:1: ( ( ( rule__ElkNodePorts__Group_1__0 )? ) )
            // InternalElkGraphJson.g:4550:1: ( ( rule__ElkNodePorts__Group_1__0 )? )
            {
            // InternalElkGraphJson.g:4550:1: ( ( rule__ElkNodePorts__Group_1__0 )? )
            // InternalElkGraphJson.g:4551:2: ( rule__ElkNodePorts__Group_1__0 )?
            {
             before(grammarAccess.getElkNodePortsAccess().getGroup_1()); 
            // InternalElkGraphJson.g:4552:2: ( rule__ElkNodePorts__Group_1__0 )?
            int alt45=2;
            int LA45_0 = input.LA(1);

            if ( (LA45_0==58) ) {
                alt45=1;
            }
            switch (alt45) {
                case 1 :
                    // InternalElkGraphJson.g:4552:3: rule__ElkNodePorts__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ElkNodePorts__Group_1__0();

                    state._fsp--;


                    }
                    break;

            }

             after(grammarAccess.getElkNodePortsAccess().getGroup_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group__1__Impl"


    // $ANTLR start "rule__ElkNodePorts__Group__2"
    // InternalElkGraphJson.g:4560:1: rule__ElkNodePorts__Group__2 : rule__ElkNodePorts__Group__2__Impl rule__ElkNodePorts__Group__3 ;
    public final void rule__ElkNodePorts__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4564:1: ( rule__ElkNodePorts__Group__2__Impl rule__ElkNodePorts__Group__3 )
            // InternalElkGraphJson.g:4565:2: rule__ElkNodePorts__Group__2__Impl rule__ElkNodePorts__Group__3
            {
            pushFollow(FOLLOW_15);
            rule__ElkNodePorts__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodePorts__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group__2"


    // $ANTLR start "rule__ElkNodePorts__Group__2__Impl"
    // InternalElkGraphJson.g:4572:1: rule__ElkNodePorts__Group__2__Impl : ( ( ',' )? ) ;
    public final void rule__ElkNodePorts__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4576:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:4577:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:4577:1: ( ( ',' )? )
            // InternalElkGraphJson.g:4578:2: ( ',' )?
            {
             before(grammarAccess.getElkNodePortsAccess().getCommaKeyword_2()); 
            // InternalElkGraphJson.g:4579:2: ( ',' )?
            int alt46=2;
            int LA46_0 = input.LA(1);

            if ( (LA46_0==59) ) {
                alt46=1;
            }
            switch (alt46) {
                case 1 :
                    // InternalElkGraphJson.g:4579:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getElkNodePortsAccess().getCommaKeyword_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group__2__Impl"


    // $ANTLR start "rule__ElkNodePorts__Group__3"
    // InternalElkGraphJson.g:4587:1: rule__ElkNodePorts__Group__3 : rule__ElkNodePorts__Group__3__Impl ;
    public final void rule__ElkNodePorts__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4591:1: ( rule__ElkNodePorts__Group__3__Impl )
            // InternalElkGraphJson.g:4592:2: rule__ElkNodePorts__Group__3__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodePorts__Group__3__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group__3"


    // $ANTLR start "rule__ElkNodePorts__Group__3__Impl"
    // InternalElkGraphJson.g:4598:1: rule__ElkNodePorts__Group__3__Impl : ( ']' ) ;
    public final void rule__ElkNodePorts__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4602:1: ( ( ']' ) )
            // InternalElkGraphJson.g:4603:1: ( ']' )
            {
            // InternalElkGraphJson.g:4603:1: ( ']' )
            // InternalElkGraphJson.g:4604:2: ']'
            {
             before(grammarAccess.getElkNodePortsAccess().getRightSquareBracketKeyword_3()); 
            match(input,63,FOLLOW_2); 
             after(grammarAccess.getElkNodePortsAccess().getRightSquareBracketKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group__3__Impl"


    // $ANTLR start "rule__ElkNodePorts__Group_1__0"
    // InternalElkGraphJson.g:4614:1: rule__ElkNodePorts__Group_1__0 : rule__ElkNodePorts__Group_1__0__Impl rule__ElkNodePorts__Group_1__1 ;
    public final void rule__ElkNodePorts__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4618:1: ( rule__ElkNodePorts__Group_1__0__Impl rule__ElkNodePorts__Group_1__1 )
            // InternalElkGraphJson.g:4619:2: rule__ElkNodePorts__Group_1__0__Impl rule__ElkNodePorts__Group_1__1
            {
            pushFollow(FOLLOW_5);
            rule__ElkNodePorts__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodePorts__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group_1__0"


    // $ANTLR start "rule__ElkNodePorts__Group_1__0__Impl"
    // InternalElkGraphJson.g:4626:1: rule__ElkNodePorts__Group_1__0__Impl : ( ( rule__ElkNodePorts__PortsAssignment_1_0 ) ) ;
    public final void rule__ElkNodePorts__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4630:1: ( ( ( rule__ElkNodePorts__PortsAssignment_1_0 ) ) )
            // InternalElkGraphJson.g:4631:1: ( ( rule__ElkNodePorts__PortsAssignment_1_0 ) )
            {
            // InternalElkGraphJson.g:4631:1: ( ( rule__ElkNodePorts__PortsAssignment_1_0 ) )
            // InternalElkGraphJson.g:4632:2: ( rule__ElkNodePorts__PortsAssignment_1_0 )
            {
             before(grammarAccess.getElkNodePortsAccess().getPortsAssignment_1_0()); 
            // InternalElkGraphJson.g:4633:2: ( rule__ElkNodePorts__PortsAssignment_1_0 )
            // InternalElkGraphJson.g:4633:3: rule__ElkNodePorts__PortsAssignment_1_0
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodePorts__PortsAssignment_1_0();

            state._fsp--;


            }

             after(grammarAccess.getElkNodePortsAccess().getPortsAssignment_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group_1__0__Impl"


    // $ANTLR start "rule__ElkNodePorts__Group_1__1"
    // InternalElkGraphJson.g:4641:1: rule__ElkNodePorts__Group_1__1 : rule__ElkNodePorts__Group_1__1__Impl ;
    public final void rule__ElkNodePorts__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4645:1: ( rule__ElkNodePorts__Group_1__1__Impl )
            // InternalElkGraphJson.g:4646:2: rule__ElkNodePorts__Group_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodePorts__Group_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group_1__1"


    // $ANTLR start "rule__ElkNodePorts__Group_1__1__Impl"
    // InternalElkGraphJson.g:4652:1: rule__ElkNodePorts__Group_1__1__Impl : ( ( rule__ElkNodePorts__Group_1_1__0 )* ) ;
    public final void rule__ElkNodePorts__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4656:1: ( ( ( rule__ElkNodePorts__Group_1_1__0 )* ) )
            // InternalElkGraphJson.g:4657:1: ( ( rule__ElkNodePorts__Group_1_1__0 )* )
            {
            // InternalElkGraphJson.g:4657:1: ( ( rule__ElkNodePorts__Group_1_1__0 )* )
            // InternalElkGraphJson.g:4658:2: ( rule__ElkNodePorts__Group_1_1__0 )*
            {
             before(grammarAccess.getElkNodePortsAccess().getGroup_1_1()); 
            // InternalElkGraphJson.g:4659:2: ( rule__ElkNodePorts__Group_1_1__0 )*
            loop47:
            do {
                int alt47=2;
                int LA47_0 = input.LA(1);

                if ( (LA47_0==59) ) {
                    int LA47_1 = input.LA(2);

                    if ( (LA47_1==58) ) {
                        alt47=1;
                    }


                }


                switch (alt47) {
            	case 1 :
                    // InternalElkGraphJson.g:4659:3: rule__ElkNodePorts__Group_1_1__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__ElkNodePorts__Group_1_1__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop47;
                }
            } while (true);

             after(grammarAccess.getElkNodePortsAccess().getGroup_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group_1__1__Impl"


    // $ANTLR start "rule__ElkNodePorts__Group_1_1__0"
    // InternalElkGraphJson.g:4668:1: rule__ElkNodePorts__Group_1_1__0 : rule__ElkNodePorts__Group_1_1__0__Impl rule__ElkNodePorts__Group_1_1__1 ;
    public final void rule__ElkNodePorts__Group_1_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4672:1: ( rule__ElkNodePorts__Group_1_1__0__Impl rule__ElkNodePorts__Group_1_1__1 )
            // InternalElkGraphJson.g:4673:2: rule__ElkNodePorts__Group_1_1__0__Impl rule__ElkNodePorts__Group_1_1__1
            {
            pushFollow(FOLLOW_3);
            rule__ElkNodePorts__Group_1_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodePorts__Group_1_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group_1_1__0"


    // $ANTLR start "rule__ElkNodePorts__Group_1_1__0__Impl"
    // InternalElkGraphJson.g:4680:1: rule__ElkNodePorts__Group_1_1__0__Impl : ( ',' ) ;
    public final void rule__ElkNodePorts__Group_1_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4684:1: ( ( ',' ) )
            // InternalElkGraphJson.g:4685:1: ( ',' )
            {
            // InternalElkGraphJson.g:4685:1: ( ',' )
            // InternalElkGraphJson.g:4686:2: ','
            {
             before(grammarAccess.getElkNodePortsAccess().getCommaKeyword_1_1_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getElkNodePortsAccess().getCommaKeyword_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group_1_1__0__Impl"


    // $ANTLR start "rule__ElkNodePorts__Group_1_1__1"
    // InternalElkGraphJson.g:4695:1: rule__ElkNodePorts__Group_1_1__1 : rule__ElkNodePorts__Group_1_1__1__Impl ;
    public final void rule__ElkNodePorts__Group_1_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4699:1: ( rule__ElkNodePorts__Group_1_1__1__Impl )
            // InternalElkGraphJson.g:4700:2: rule__ElkNodePorts__Group_1_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodePorts__Group_1_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group_1_1__1"


    // $ANTLR start "rule__ElkNodePorts__Group_1_1__1__Impl"
    // InternalElkGraphJson.g:4706:1: rule__ElkNodePorts__Group_1_1__1__Impl : ( ( rule__ElkNodePorts__PortsAssignment_1_1_1 ) ) ;
    public final void rule__ElkNodePorts__Group_1_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4710:1: ( ( ( rule__ElkNodePorts__PortsAssignment_1_1_1 ) ) )
            // InternalElkGraphJson.g:4711:1: ( ( rule__ElkNodePorts__PortsAssignment_1_1_1 ) )
            {
            // InternalElkGraphJson.g:4711:1: ( ( rule__ElkNodePorts__PortsAssignment_1_1_1 ) )
            // InternalElkGraphJson.g:4712:2: ( rule__ElkNodePorts__PortsAssignment_1_1_1 )
            {
             before(grammarAccess.getElkNodePortsAccess().getPortsAssignment_1_1_1()); 
            // InternalElkGraphJson.g:4713:2: ( rule__ElkNodePorts__PortsAssignment_1_1_1 )
            // InternalElkGraphJson.g:4713:3: rule__ElkNodePorts__PortsAssignment_1_1_1
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodePorts__PortsAssignment_1_1_1();

            state._fsp--;


            }

             after(grammarAccess.getElkNodePortsAccess().getPortsAssignment_1_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__Group_1_1__1__Impl"


    // $ANTLR start "rule__ElkNodeEdges__Group__0"
    // InternalElkGraphJson.g:4722:1: rule__ElkNodeEdges__Group__0 : rule__ElkNodeEdges__Group__0__Impl rule__ElkNodeEdges__Group__1 ;
    public final void rule__ElkNodeEdges__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4726:1: ( rule__ElkNodeEdges__Group__0__Impl rule__ElkNodeEdges__Group__1 )
            // InternalElkGraphJson.g:4727:2: rule__ElkNodeEdges__Group__0__Impl rule__ElkNodeEdges__Group__1
            {
            pushFollow(FOLLOW_15);
            rule__ElkNodeEdges__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodeEdges__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group__0"


    // $ANTLR start "rule__ElkNodeEdges__Group__0__Impl"
    // InternalElkGraphJson.g:4734:1: rule__ElkNodeEdges__Group__0__Impl : ( '[' ) ;
    public final void rule__ElkNodeEdges__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4738:1: ( ( '[' ) )
            // InternalElkGraphJson.g:4739:1: ( '[' )
            {
            // InternalElkGraphJson.g:4739:1: ( '[' )
            // InternalElkGraphJson.g:4740:2: '['
            {
             before(grammarAccess.getElkNodeEdgesAccess().getLeftSquareBracketKeyword_0()); 
            match(input,62,FOLLOW_2); 
             after(grammarAccess.getElkNodeEdgesAccess().getLeftSquareBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group__0__Impl"


    // $ANTLR start "rule__ElkNodeEdges__Group__1"
    // InternalElkGraphJson.g:4749:1: rule__ElkNodeEdges__Group__1 : rule__ElkNodeEdges__Group__1__Impl rule__ElkNodeEdges__Group__2 ;
    public final void rule__ElkNodeEdges__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4753:1: ( rule__ElkNodeEdges__Group__1__Impl rule__ElkNodeEdges__Group__2 )
            // InternalElkGraphJson.g:4754:2: rule__ElkNodeEdges__Group__1__Impl rule__ElkNodeEdges__Group__2
            {
            pushFollow(FOLLOW_15);
            rule__ElkNodeEdges__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodeEdges__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group__1"


    // $ANTLR start "rule__ElkNodeEdges__Group__1__Impl"
    // InternalElkGraphJson.g:4761:1: rule__ElkNodeEdges__Group__1__Impl : ( ( rule__ElkNodeEdges__Group_1__0 )? ) ;
    public final void rule__ElkNodeEdges__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4765:1: ( ( ( rule__ElkNodeEdges__Group_1__0 )? ) )
            // InternalElkGraphJson.g:4766:1: ( ( rule__ElkNodeEdges__Group_1__0 )? )
            {
            // InternalElkGraphJson.g:4766:1: ( ( rule__ElkNodeEdges__Group_1__0 )? )
            // InternalElkGraphJson.g:4767:2: ( rule__ElkNodeEdges__Group_1__0 )?
            {
             before(grammarAccess.getElkNodeEdgesAccess().getGroup_1()); 
            // InternalElkGraphJson.g:4768:2: ( rule__ElkNodeEdges__Group_1__0 )?
            int alt48=2;
            int LA48_0 = input.LA(1);

            if ( (LA48_0==58) ) {
                alt48=1;
            }
            switch (alt48) {
                case 1 :
                    // InternalElkGraphJson.g:4768:3: rule__ElkNodeEdges__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ElkNodeEdges__Group_1__0();

                    state._fsp--;


                    }
                    break;

            }

             after(grammarAccess.getElkNodeEdgesAccess().getGroup_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group__1__Impl"


    // $ANTLR start "rule__ElkNodeEdges__Group__2"
    // InternalElkGraphJson.g:4776:1: rule__ElkNodeEdges__Group__2 : rule__ElkNodeEdges__Group__2__Impl rule__ElkNodeEdges__Group__3 ;
    public final void rule__ElkNodeEdges__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4780:1: ( rule__ElkNodeEdges__Group__2__Impl rule__ElkNodeEdges__Group__3 )
            // InternalElkGraphJson.g:4781:2: rule__ElkNodeEdges__Group__2__Impl rule__ElkNodeEdges__Group__3
            {
            pushFollow(FOLLOW_15);
            rule__ElkNodeEdges__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodeEdges__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group__2"


    // $ANTLR start "rule__ElkNodeEdges__Group__2__Impl"
    // InternalElkGraphJson.g:4788:1: rule__ElkNodeEdges__Group__2__Impl : ( ( ',' )? ) ;
    public final void rule__ElkNodeEdges__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4792:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:4793:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:4793:1: ( ( ',' )? )
            // InternalElkGraphJson.g:4794:2: ( ',' )?
            {
             before(grammarAccess.getElkNodeEdgesAccess().getCommaKeyword_2()); 
            // InternalElkGraphJson.g:4795:2: ( ',' )?
            int alt49=2;
            int LA49_0 = input.LA(1);

            if ( (LA49_0==59) ) {
                alt49=1;
            }
            switch (alt49) {
                case 1 :
                    // InternalElkGraphJson.g:4795:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getElkNodeEdgesAccess().getCommaKeyword_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group__2__Impl"


    // $ANTLR start "rule__ElkNodeEdges__Group__3"
    // InternalElkGraphJson.g:4803:1: rule__ElkNodeEdges__Group__3 : rule__ElkNodeEdges__Group__3__Impl ;
    public final void rule__ElkNodeEdges__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4807:1: ( rule__ElkNodeEdges__Group__3__Impl )
            // InternalElkGraphJson.g:4808:2: rule__ElkNodeEdges__Group__3__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeEdges__Group__3__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group__3"


    // $ANTLR start "rule__ElkNodeEdges__Group__3__Impl"
    // InternalElkGraphJson.g:4814:1: rule__ElkNodeEdges__Group__3__Impl : ( ']' ) ;
    public final void rule__ElkNodeEdges__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4818:1: ( ( ']' ) )
            // InternalElkGraphJson.g:4819:1: ( ']' )
            {
            // InternalElkGraphJson.g:4819:1: ( ']' )
            // InternalElkGraphJson.g:4820:2: ']'
            {
             before(grammarAccess.getElkNodeEdgesAccess().getRightSquareBracketKeyword_3()); 
            match(input,63,FOLLOW_2); 
             after(grammarAccess.getElkNodeEdgesAccess().getRightSquareBracketKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group__3__Impl"


    // $ANTLR start "rule__ElkNodeEdges__Group_1__0"
    // InternalElkGraphJson.g:4830:1: rule__ElkNodeEdges__Group_1__0 : rule__ElkNodeEdges__Group_1__0__Impl rule__ElkNodeEdges__Group_1__1 ;
    public final void rule__ElkNodeEdges__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4834:1: ( rule__ElkNodeEdges__Group_1__0__Impl rule__ElkNodeEdges__Group_1__1 )
            // InternalElkGraphJson.g:4835:2: rule__ElkNodeEdges__Group_1__0__Impl rule__ElkNodeEdges__Group_1__1
            {
            pushFollow(FOLLOW_5);
            rule__ElkNodeEdges__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodeEdges__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group_1__0"


    // $ANTLR start "rule__ElkNodeEdges__Group_1__0__Impl"
    // InternalElkGraphJson.g:4842:1: rule__ElkNodeEdges__Group_1__0__Impl : ( ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_0 ) ) ;
    public final void rule__ElkNodeEdges__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4846:1: ( ( ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_0 ) ) )
            // InternalElkGraphJson.g:4847:1: ( ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_0 ) )
            {
            // InternalElkGraphJson.g:4847:1: ( ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_0 ) )
            // InternalElkGraphJson.g:4848:2: ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_0 )
            {
             before(grammarAccess.getElkNodeEdgesAccess().getContainedEdgesAssignment_1_0()); 
            // InternalElkGraphJson.g:4849:2: ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_0 )
            // InternalElkGraphJson.g:4849:3: rule__ElkNodeEdges__ContainedEdgesAssignment_1_0
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeEdges__ContainedEdgesAssignment_1_0();

            state._fsp--;


            }

             after(grammarAccess.getElkNodeEdgesAccess().getContainedEdgesAssignment_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group_1__0__Impl"


    // $ANTLR start "rule__ElkNodeEdges__Group_1__1"
    // InternalElkGraphJson.g:4857:1: rule__ElkNodeEdges__Group_1__1 : rule__ElkNodeEdges__Group_1__1__Impl ;
    public final void rule__ElkNodeEdges__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4861:1: ( rule__ElkNodeEdges__Group_1__1__Impl )
            // InternalElkGraphJson.g:4862:2: rule__ElkNodeEdges__Group_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeEdges__Group_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group_1__1"


    // $ANTLR start "rule__ElkNodeEdges__Group_1__1__Impl"
    // InternalElkGraphJson.g:4868:1: rule__ElkNodeEdges__Group_1__1__Impl : ( ( rule__ElkNodeEdges__Group_1_1__0 )* ) ;
    public final void rule__ElkNodeEdges__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4872:1: ( ( ( rule__ElkNodeEdges__Group_1_1__0 )* ) )
            // InternalElkGraphJson.g:4873:1: ( ( rule__ElkNodeEdges__Group_1_1__0 )* )
            {
            // InternalElkGraphJson.g:4873:1: ( ( rule__ElkNodeEdges__Group_1_1__0 )* )
            // InternalElkGraphJson.g:4874:2: ( rule__ElkNodeEdges__Group_1_1__0 )*
            {
             before(grammarAccess.getElkNodeEdgesAccess().getGroup_1_1()); 
            // InternalElkGraphJson.g:4875:2: ( rule__ElkNodeEdges__Group_1_1__0 )*
            loop50:
            do {
                int alt50=2;
                int LA50_0 = input.LA(1);

                if ( (LA50_0==59) ) {
                    int LA50_1 = input.LA(2);

                    if ( (LA50_1==58) ) {
                        alt50=1;
                    }


                }


                switch (alt50) {
            	case 1 :
                    // InternalElkGraphJson.g:4875:3: rule__ElkNodeEdges__Group_1_1__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__ElkNodeEdges__Group_1_1__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop50;
                }
            } while (true);

             after(grammarAccess.getElkNodeEdgesAccess().getGroup_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group_1__1__Impl"


    // $ANTLR start "rule__ElkNodeEdges__Group_1_1__0"
    // InternalElkGraphJson.g:4884:1: rule__ElkNodeEdges__Group_1_1__0 : rule__ElkNodeEdges__Group_1_1__0__Impl rule__ElkNodeEdges__Group_1_1__1 ;
    public final void rule__ElkNodeEdges__Group_1_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4888:1: ( rule__ElkNodeEdges__Group_1_1__0__Impl rule__ElkNodeEdges__Group_1_1__1 )
            // InternalElkGraphJson.g:4889:2: rule__ElkNodeEdges__Group_1_1__0__Impl rule__ElkNodeEdges__Group_1_1__1
            {
            pushFollow(FOLLOW_3);
            rule__ElkNodeEdges__Group_1_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkNodeEdges__Group_1_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group_1_1__0"


    // $ANTLR start "rule__ElkNodeEdges__Group_1_1__0__Impl"
    // InternalElkGraphJson.g:4896:1: rule__ElkNodeEdges__Group_1_1__0__Impl : ( ',' ) ;
    public final void rule__ElkNodeEdges__Group_1_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4900:1: ( ( ',' ) )
            // InternalElkGraphJson.g:4901:1: ( ',' )
            {
            // InternalElkGraphJson.g:4901:1: ( ',' )
            // InternalElkGraphJson.g:4902:2: ','
            {
             before(grammarAccess.getElkNodeEdgesAccess().getCommaKeyword_1_1_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getElkNodeEdgesAccess().getCommaKeyword_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group_1_1__0__Impl"


    // $ANTLR start "rule__ElkNodeEdges__Group_1_1__1"
    // InternalElkGraphJson.g:4911:1: rule__ElkNodeEdges__Group_1_1__1 : rule__ElkNodeEdges__Group_1_1__1__Impl ;
    public final void rule__ElkNodeEdges__Group_1_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4915:1: ( rule__ElkNodeEdges__Group_1_1__1__Impl )
            // InternalElkGraphJson.g:4916:2: rule__ElkNodeEdges__Group_1_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeEdges__Group_1_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group_1_1__1"


    // $ANTLR start "rule__ElkNodeEdges__Group_1_1__1__Impl"
    // InternalElkGraphJson.g:4922:1: rule__ElkNodeEdges__Group_1_1__1__Impl : ( ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1 ) ) ;
    public final void rule__ElkNodeEdges__Group_1_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4926:1: ( ( ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1 ) ) )
            // InternalElkGraphJson.g:4927:1: ( ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1 ) )
            {
            // InternalElkGraphJson.g:4927:1: ( ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1 ) )
            // InternalElkGraphJson.g:4928:2: ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1 )
            {
             before(grammarAccess.getElkNodeEdgesAccess().getContainedEdgesAssignment_1_1_1()); 
            // InternalElkGraphJson.g:4929:2: ( rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1 )
            // InternalElkGraphJson.g:4929:3: rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1
            {
            pushFollow(FOLLOW_2);
            rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1();

            state._fsp--;


            }

             after(grammarAccess.getElkNodeEdgesAccess().getContainedEdgesAssignment_1_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__Group_1_1__1__Impl"


    // $ANTLR start "rule__ElkGraphElementLabels__Group__0"
    // InternalElkGraphJson.g:4938:1: rule__ElkGraphElementLabels__Group__0 : rule__ElkGraphElementLabels__Group__0__Impl rule__ElkGraphElementLabels__Group__1 ;
    public final void rule__ElkGraphElementLabels__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4942:1: ( rule__ElkGraphElementLabels__Group__0__Impl rule__ElkGraphElementLabels__Group__1 )
            // InternalElkGraphJson.g:4943:2: rule__ElkGraphElementLabels__Group__0__Impl rule__ElkGraphElementLabels__Group__1
            {
            pushFollow(FOLLOW_15);
            rule__ElkGraphElementLabels__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkGraphElementLabels__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group__0"


    // $ANTLR start "rule__ElkGraphElementLabels__Group__0__Impl"
    // InternalElkGraphJson.g:4950:1: rule__ElkGraphElementLabels__Group__0__Impl : ( '[' ) ;
    public final void rule__ElkGraphElementLabels__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4954:1: ( ( '[' ) )
            // InternalElkGraphJson.g:4955:1: ( '[' )
            {
            // InternalElkGraphJson.g:4955:1: ( '[' )
            // InternalElkGraphJson.g:4956:2: '['
            {
             before(grammarAccess.getElkGraphElementLabelsAccess().getLeftSquareBracketKeyword_0()); 
            match(input,62,FOLLOW_2); 
             after(grammarAccess.getElkGraphElementLabelsAccess().getLeftSquareBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group__0__Impl"


    // $ANTLR start "rule__ElkGraphElementLabels__Group__1"
    // InternalElkGraphJson.g:4965:1: rule__ElkGraphElementLabels__Group__1 : rule__ElkGraphElementLabels__Group__1__Impl rule__ElkGraphElementLabels__Group__2 ;
    public final void rule__ElkGraphElementLabels__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4969:1: ( rule__ElkGraphElementLabels__Group__1__Impl rule__ElkGraphElementLabels__Group__2 )
            // InternalElkGraphJson.g:4970:2: rule__ElkGraphElementLabels__Group__1__Impl rule__ElkGraphElementLabels__Group__2
            {
            pushFollow(FOLLOW_15);
            rule__ElkGraphElementLabels__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkGraphElementLabels__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group__1"


    // $ANTLR start "rule__ElkGraphElementLabels__Group__1__Impl"
    // InternalElkGraphJson.g:4977:1: rule__ElkGraphElementLabels__Group__1__Impl : ( ( rule__ElkGraphElementLabels__Group_1__0 )? ) ;
    public final void rule__ElkGraphElementLabels__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4981:1: ( ( ( rule__ElkGraphElementLabels__Group_1__0 )? ) )
            // InternalElkGraphJson.g:4982:1: ( ( rule__ElkGraphElementLabels__Group_1__0 )? )
            {
            // InternalElkGraphJson.g:4982:1: ( ( rule__ElkGraphElementLabels__Group_1__0 )? )
            // InternalElkGraphJson.g:4983:2: ( rule__ElkGraphElementLabels__Group_1__0 )?
            {
             before(grammarAccess.getElkGraphElementLabelsAccess().getGroup_1()); 
            // InternalElkGraphJson.g:4984:2: ( rule__ElkGraphElementLabels__Group_1__0 )?
            int alt51=2;
            int LA51_0 = input.LA(1);

            if ( (LA51_0==58) ) {
                alt51=1;
            }
            switch (alt51) {
                case 1 :
                    // InternalElkGraphJson.g:4984:3: rule__ElkGraphElementLabels__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ElkGraphElementLabels__Group_1__0();

                    state._fsp--;


                    }
                    break;

            }

             after(grammarAccess.getElkGraphElementLabelsAccess().getGroup_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group__1__Impl"


    // $ANTLR start "rule__ElkGraphElementLabels__Group__2"
    // InternalElkGraphJson.g:4992:1: rule__ElkGraphElementLabels__Group__2 : rule__ElkGraphElementLabels__Group__2__Impl rule__ElkGraphElementLabels__Group__3 ;
    public final void rule__ElkGraphElementLabels__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:4996:1: ( rule__ElkGraphElementLabels__Group__2__Impl rule__ElkGraphElementLabels__Group__3 )
            // InternalElkGraphJson.g:4997:2: rule__ElkGraphElementLabels__Group__2__Impl rule__ElkGraphElementLabels__Group__3
            {
            pushFollow(FOLLOW_15);
            rule__ElkGraphElementLabels__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkGraphElementLabels__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group__2"


    // $ANTLR start "rule__ElkGraphElementLabels__Group__2__Impl"
    // InternalElkGraphJson.g:5004:1: rule__ElkGraphElementLabels__Group__2__Impl : ( ( ',' )? ) ;
    public final void rule__ElkGraphElementLabels__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5008:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:5009:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:5009:1: ( ( ',' )? )
            // InternalElkGraphJson.g:5010:2: ( ',' )?
            {
             before(grammarAccess.getElkGraphElementLabelsAccess().getCommaKeyword_2()); 
            // InternalElkGraphJson.g:5011:2: ( ',' )?
            int alt52=2;
            int LA52_0 = input.LA(1);

            if ( (LA52_0==59) ) {
                alt52=1;
            }
            switch (alt52) {
                case 1 :
                    // InternalElkGraphJson.g:5011:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getElkGraphElementLabelsAccess().getCommaKeyword_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group__2__Impl"


    // $ANTLR start "rule__ElkGraphElementLabels__Group__3"
    // InternalElkGraphJson.g:5019:1: rule__ElkGraphElementLabels__Group__3 : rule__ElkGraphElementLabels__Group__3__Impl ;
    public final void rule__ElkGraphElementLabels__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5023:1: ( rule__ElkGraphElementLabels__Group__3__Impl )
            // InternalElkGraphJson.g:5024:2: rule__ElkGraphElementLabels__Group__3__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementLabels__Group__3__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group__3"


    // $ANTLR start "rule__ElkGraphElementLabels__Group__3__Impl"
    // InternalElkGraphJson.g:5030:1: rule__ElkGraphElementLabels__Group__3__Impl : ( ']' ) ;
    public final void rule__ElkGraphElementLabels__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5034:1: ( ( ']' ) )
            // InternalElkGraphJson.g:5035:1: ( ']' )
            {
            // InternalElkGraphJson.g:5035:1: ( ']' )
            // InternalElkGraphJson.g:5036:2: ']'
            {
             before(grammarAccess.getElkGraphElementLabelsAccess().getRightSquareBracketKeyword_3()); 
            match(input,63,FOLLOW_2); 
             after(grammarAccess.getElkGraphElementLabelsAccess().getRightSquareBracketKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group__3__Impl"


    // $ANTLR start "rule__ElkGraphElementLabels__Group_1__0"
    // InternalElkGraphJson.g:5046:1: rule__ElkGraphElementLabels__Group_1__0 : rule__ElkGraphElementLabels__Group_1__0__Impl rule__ElkGraphElementLabels__Group_1__1 ;
    public final void rule__ElkGraphElementLabels__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5050:1: ( rule__ElkGraphElementLabels__Group_1__0__Impl rule__ElkGraphElementLabels__Group_1__1 )
            // InternalElkGraphJson.g:5051:2: rule__ElkGraphElementLabels__Group_1__0__Impl rule__ElkGraphElementLabels__Group_1__1
            {
            pushFollow(FOLLOW_5);
            rule__ElkGraphElementLabels__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkGraphElementLabels__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group_1__0"


    // $ANTLR start "rule__ElkGraphElementLabels__Group_1__0__Impl"
    // InternalElkGraphJson.g:5058:1: rule__ElkGraphElementLabels__Group_1__0__Impl : ( ( rule__ElkGraphElementLabels__LabelsAssignment_1_0 ) ) ;
    public final void rule__ElkGraphElementLabels__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5062:1: ( ( ( rule__ElkGraphElementLabels__LabelsAssignment_1_0 ) ) )
            // InternalElkGraphJson.g:5063:1: ( ( rule__ElkGraphElementLabels__LabelsAssignment_1_0 ) )
            {
            // InternalElkGraphJson.g:5063:1: ( ( rule__ElkGraphElementLabels__LabelsAssignment_1_0 ) )
            // InternalElkGraphJson.g:5064:2: ( rule__ElkGraphElementLabels__LabelsAssignment_1_0 )
            {
             before(grammarAccess.getElkGraphElementLabelsAccess().getLabelsAssignment_1_0()); 
            // InternalElkGraphJson.g:5065:2: ( rule__ElkGraphElementLabels__LabelsAssignment_1_0 )
            // InternalElkGraphJson.g:5065:3: rule__ElkGraphElementLabels__LabelsAssignment_1_0
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementLabels__LabelsAssignment_1_0();

            state._fsp--;


            }

             after(grammarAccess.getElkGraphElementLabelsAccess().getLabelsAssignment_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group_1__0__Impl"


    // $ANTLR start "rule__ElkGraphElementLabels__Group_1__1"
    // InternalElkGraphJson.g:5073:1: rule__ElkGraphElementLabels__Group_1__1 : rule__ElkGraphElementLabels__Group_1__1__Impl ;
    public final void rule__ElkGraphElementLabels__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5077:1: ( rule__ElkGraphElementLabels__Group_1__1__Impl )
            // InternalElkGraphJson.g:5078:2: rule__ElkGraphElementLabels__Group_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementLabels__Group_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group_1__1"


    // $ANTLR start "rule__ElkGraphElementLabels__Group_1__1__Impl"
    // InternalElkGraphJson.g:5084:1: rule__ElkGraphElementLabels__Group_1__1__Impl : ( ( rule__ElkGraphElementLabels__Group_1_1__0 )* ) ;
    public final void rule__ElkGraphElementLabels__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5088:1: ( ( ( rule__ElkGraphElementLabels__Group_1_1__0 )* ) )
            // InternalElkGraphJson.g:5089:1: ( ( rule__ElkGraphElementLabels__Group_1_1__0 )* )
            {
            // InternalElkGraphJson.g:5089:1: ( ( rule__ElkGraphElementLabels__Group_1_1__0 )* )
            // InternalElkGraphJson.g:5090:2: ( rule__ElkGraphElementLabels__Group_1_1__0 )*
            {
             before(grammarAccess.getElkGraphElementLabelsAccess().getGroup_1_1()); 
            // InternalElkGraphJson.g:5091:2: ( rule__ElkGraphElementLabels__Group_1_1__0 )*
            loop53:
            do {
                int alt53=2;
                int LA53_0 = input.LA(1);

                if ( (LA53_0==59) ) {
                    int LA53_1 = input.LA(2);

                    if ( (LA53_1==58) ) {
                        alt53=1;
                    }


                }


                switch (alt53) {
            	case 1 :
                    // InternalElkGraphJson.g:5091:3: rule__ElkGraphElementLabels__Group_1_1__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__ElkGraphElementLabels__Group_1_1__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop53;
                }
            } while (true);

             after(grammarAccess.getElkGraphElementLabelsAccess().getGroup_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group_1__1__Impl"


    // $ANTLR start "rule__ElkGraphElementLabels__Group_1_1__0"
    // InternalElkGraphJson.g:5100:1: rule__ElkGraphElementLabels__Group_1_1__0 : rule__ElkGraphElementLabels__Group_1_1__0__Impl rule__ElkGraphElementLabels__Group_1_1__1 ;
    public final void rule__ElkGraphElementLabels__Group_1_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5104:1: ( rule__ElkGraphElementLabels__Group_1_1__0__Impl rule__ElkGraphElementLabels__Group_1_1__1 )
            // InternalElkGraphJson.g:5105:2: rule__ElkGraphElementLabels__Group_1_1__0__Impl rule__ElkGraphElementLabels__Group_1_1__1
            {
            pushFollow(FOLLOW_3);
            rule__ElkGraphElementLabels__Group_1_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkGraphElementLabels__Group_1_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group_1_1__0"


    // $ANTLR start "rule__ElkGraphElementLabels__Group_1_1__0__Impl"
    // InternalElkGraphJson.g:5112:1: rule__ElkGraphElementLabels__Group_1_1__0__Impl : ( ',' ) ;
    public final void rule__ElkGraphElementLabels__Group_1_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5116:1: ( ( ',' ) )
            // InternalElkGraphJson.g:5117:1: ( ',' )
            {
            // InternalElkGraphJson.g:5117:1: ( ',' )
            // InternalElkGraphJson.g:5118:2: ','
            {
             before(grammarAccess.getElkGraphElementLabelsAccess().getCommaKeyword_1_1_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getElkGraphElementLabelsAccess().getCommaKeyword_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group_1_1__0__Impl"


    // $ANTLR start "rule__ElkGraphElementLabels__Group_1_1__1"
    // InternalElkGraphJson.g:5127:1: rule__ElkGraphElementLabels__Group_1_1__1 : rule__ElkGraphElementLabels__Group_1_1__1__Impl ;
    public final void rule__ElkGraphElementLabels__Group_1_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5131:1: ( rule__ElkGraphElementLabels__Group_1_1__1__Impl )
            // InternalElkGraphJson.g:5132:2: rule__ElkGraphElementLabels__Group_1_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementLabels__Group_1_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group_1_1__1"


    // $ANTLR start "rule__ElkGraphElementLabels__Group_1_1__1__Impl"
    // InternalElkGraphJson.g:5138:1: rule__ElkGraphElementLabels__Group_1_1__1__Impl : ( ( rule__ElkGraphElementLabels__LabelsAssignment_1_1_1 ) ) ;
    public final void rule__ElkGraphElementLabels__Group_1_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5142:1: ( ( ( rule__ElkGraphElementLabels__LabelsAssignment_1_1_1 ) ) )
            // InternalElkGraphJson.g:5143:1: ( ( rule__ElkGraphElementLabels__LabelsAssignment_1_1_1 ) )
            {
            // InternalElkGraphJson.g:5143:1: ( ( rule__ElkGraphElementLabels__LabelsAssignment_1_1_1 ) )
            // InternalElkGraphJson.g:5144:2: ( rule__ElkGraphElementLabels__LabelsAssignment_1_1_1 )
            {
             before(grammarAccess.getElkGraphElementLabelsAccess().getLabelsAssignment_1_1_1()); 
            // InternalElkGraphJson.g:5145:2: ( rule__ElkGraphElementLabels__LabelsAssignment_1_1_1 )
            // InternalElkGraphJson.g:5145:3: rule__ElkGraphElementLabels__LabelsAssignment_1_1_1
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementLabels__LabelsAssignment_1_1_1();

            state._fsp--;


            }

             after(grammarAccess.getElkGraphElementLabelsAccess().getLabelsAssignment_1_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__Group_1_1__1__Impl"


    // $ANTLR start "rule__ElkGraphElementProperties__Group__0"
    // InternalElkGraphJson.g:5154:1: rule__ElkGraphElementProperties__Group__0 : rule__ElkGraphElementProperties__Group__0__Impl rule__ElkGraphElementProperties__Group__1 ;
    public final void rule__ElkGraphElementProperties__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5158:1: ( rule__ElkGraphElementProperties__Group__0__Impl rule__ElkGraphElementProperties__Group__1 )
            // InternalElkGraphJson.g:5159:2: rule__ElkGraphElementProperties__Group__0__Impl rule__ElkGraphElementProperties__Group__1
            {
            pushFollow(FOLLOW_16);
            rule__ElkGraphElementProperties__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkGraphElementProperties__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group__0"


    // $ANTLR start "rule__ElkGraphElementProperties__Group__0__Impl"
    // InternalElkGraphJson.g:5166:1: rule__ElkGraphElementProperties__Group__0__Impl : ( '{' ) ;
    public final void rule__ElkGraphElementProperties__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5170:1: ( ( '{' ) )
            // InternalElkGraphJson.g:5171:1: ( '{' )
            {
            // InternalElkGraphJson.g:5171:1: ( '{' )
            // InternalElkGraphJson.g:5172:2: '{'
            {
             before(grammarAccess.getElkGraphElementPropertiesAccess().getLeftCurlyBracketKeyword_0()); 
            match(input,58,FOLLOW_2); 
             after(grammarAccess.getElkGraphElementPropertiesAccess().getLeftCurlyBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group__0__Impl"


    // $ANTLR start "rule__ElkGraphElementProperties__Group__1"
    // InternalElkGraphJson.g:5181:1: rule__ElkGraphElementProperties__Group__1 : rule__ElkGraphElementProperties__Group__1__Impl rule__ElkGraphElementProperties__Group__2 ;
    public final void rule__ElkGraphElementProperties__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5185:1: ( rule__ElkGraphElementProperties__Group__1__Impl rule__ElkGraphElementProperties__Group__2 )
            // InternalElkGraphJson.g:5186:2: rule__ElkGraphElementProperties__Group__1__Impl rule__ElkGraphElementProperties__Group__2
            {
            pushFollow(FOLLOW_16);
            rule__ElkGraphElementProperties__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkGraphElementProperties__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group__1"


    // $ANTLR start "rule__ElkGraphElementProperties__Group__1__Impl"
    // InternalElkGraphJson.g:5193:1: rule__ElkGraphElementProperties__Group__1__Impl : ( ( rule__ElkGraphElementProperties__Group_1__0 )? ) ;
    public final void rule__ElkGraphElementProperties__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5197:1: ( ( ( rule__ElkGraphElementProperties__Group_1__0 )? ) )
            // InternalElkGraphJson.g:5198:1: ( ( rule__ElkGraphElementProperties__Group_1__0 )? )
            {
            // InternalElkGraphJson.g:5198:1: ( ( rule__ElkGraphElementProperties__Group_1__0 )? )
            // InternalElkGraphJson.g:5199:2: ( rule__ElkGraphElementProperties__Group_1__0 )?
            {
             before(grammarAccess.getElkGraphElementPropertiesAccess().getGroup_1()); 
            // InternalElkGraphJson.g:5200:2: ( rule__ElkGraphElementProperties__Group_1__0 )?
            int alt54=2;
            int LA54_0 = input.LA(1);

            if ( ((LA54_0>=RULE_STRING && LA54_0<=RULE_ID)) ) {
                alt54=1;
            }
            switch (alt54) {
                case 1 :
                    // InternalElkGraphJson.g:5200:3: rule__ElkGraphElementProperties__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ElkGraphElementProperties__Group_1__0();

                    state._fsp--;


                    }
                    break;

            }

             after(grammarAccess.getElkGraphElementPropertiesAccess().getGroup_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group__1__Impl"


    // $ANTLR start "rule__ElkGraphElementProperties__Group__2"
    // InternalElkGraphJson.g:5208:1: rule__ElkGraphElementProperties__Group__2 : rule__ElkGraphElementProperties__Group__2__Impl rule__ElkGraphElementProperties__Group__3 ;
    public final void rule__ElkGraphElementProperties__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5212:1: ( rule__ElkGraphElementProperties__Group__2__Impl rule__ElkGraphElementProperties__Group__3 )
            // InternalElkGraphJson.g:5213:2: rule__ElkGraphElementProperties__Group__2__Impl rule__ElkGraphElementProperties__Group__3
            {
            pushFollow(FOLLOW_16);
            rule__ElkGraphElementProperties__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkGraphElementProperties__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group__2"


    // $ANTLR start "rule__ElkGraphElementProperties__Group__2__Impl"
    // InternalElkGraphJson.g:5220:1: rule__ElkGraphElementProperties__Group__2__Impl : ( ( ',' )? ) ;
    public final void rule__ElkGraphElementProperties__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5224:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:5225:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:5225:1: ( ( ',' )? )
            // InternalElkGraphJson.g:5226:2: ( ',' )?
            {
             before(grammarAccess.getElkGraphElementPropertiesAccess().getCommaKeyword_2()); 
            // InternalElkGraphJson.g:5227:2: ( ',' )?
            int alt55=2;
            int LA55_0 = input.LA(1);

            if ( (LA55_0==59) ) {
                alt55=1;
            }
            switch (alt55) {
                case 1 :
                    // InternalElkGraphJson.g:5227:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getElkGraphElementPropertiesAccess().getCommaKeyword_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group__2__Impl"


    // $ANTLR start "rule__ElkGraphElementProperties__Group__3"
    // InternalElkGraphJson.g:5235:1: rule__ElkGraphElementProperties__Group__3 : rule__ElkGraphElementProperties__Group__3__Impl ;
    public final void rule__ElkGraphElementProperties__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5239:1: ( rule__ElkGraphElementProperties__Group__3__Impl )
            // InternalElkGraphJson.g:5240:2: rule__ElkGraphElementProperties__Group__3__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementProperties__Group__3__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group__3"


    // $ANTLR start "rule__ElkGraphElementProperties__Group__3__Impl"
    // InternalElkGraphJson.g:5246:1: rule__ElkGraphElementProperties__Group__3__Impl : ( '}' ) ;
    public final void rule__ElkGraphElementProperties__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5250:1: ( ( '}' ) )
            // InternalElkGraphJson.g:5251:1: ( '}' )
            {
            // InternalElkGraphJson.g:5251:1: ( '}' )
            // InternalElkGraphJson.g:5252:2: '}'
            {
             before(grammarAccess.getElkGraphElementPropertiesAccess().getRightCurlyBracketKeyword_3()); 
            match(input,60,FOLLOW_2); 
             after(grammarAccess.getElkGraphElementPropertiesAccess().getRightCurlyBracketKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group__3__Impl"


    // $ANTLR start "rule__ElkGraphElementProperties__Group_1__0"
    // InternalElkGraphJson.g:5262:1: rule__ElkGraphElementProperties__Group_1__0 : rule__ElkGraphElementProperties__Group_1__0__Impl rule__ElkGraphElementProperties__Group_1__1 ;
    public final void rule__ElkGraphElementProperties__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5266:1: ( rule__ElkGraphElementProperties__Group_1__0__Impl rule__ElkGraphElementProperties__Group_1__1 )
            // InternalElkGraphJson.g:5267:2: rule__ElkGraphElementProperties__Group_1__0__Impl rule__ElkGraphElementProperties__Group_1__1
            {
            pushFollow(FOLLOW_5);
            rule__ElkGraphElementProperties__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkGraphElementProperties__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group_1__0"


    // $ANTLR start "rule__ElkGraphElementProperties__Group_1__0__Impl"
    // InternalElkGraphJson.g:5274:1: rule__ElkGraphElementProperties__Group_1__0__Impl : ( ( rule__ElkGraphElementProperties__PropertiesAssignment_1_0 ) ) ;
    public final void rule__ElkGraphElementProperties__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5278:1: ( ( ( rule__ElkGraphElementProperties__PropertiesAssignment_1_0 ) ) )
            // InternalElkGraphJson.g:5279:1: ( ( rule__ElkGraphElementProperties__PropertiesAssignment_1_0 ) )
            {
            // InternalElkGraphJson.g:5279:1: ( ( rule__ElkGraphElementProperties__PropertiesAssignment_1_0 ) )
            // InternalElkGraphJson.g:5280:2: ( rule__ElkGraphElementProperties__PropertiesAssignment_1_0 )
            {
             before(grammarAccess.getElkGraphElementPropertiesAccess().getPropertiesAssignment_1_0()); 
            // InternalElkGraphJson.g:5281:2: ( rule__ElkGraphElementProperties__PropertiesAssignment_1_0 )
            // InternalElkGraphJson.g:5281:3: rule__ElkGraphElementProperties__PropertiesAssignment_1_0
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementProperties__PropertiesAssignment_1_0();

            state._fsp--;


            }

             after(grammarAccess.getElkGraphElementPropertiesAccess().getPropertiesAssignment_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group_1__0__Impl"


    // $ANTLR start "rule__ElkGraphElementProperties__Group_1__1"
    // InternalElkGraphJson.g:5289:1: rule__ElkGraphElementProperties__Group_1__1 : rule__ElkGraphElementProperties__Group_1__1__Impl ;
    public final void rule__ElkGraphElementProperties__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5293:1: ( rule__ElkGraphElementProperties__Group_1__1__Impl )
            // InternalElkGraphJson.g:5294:2: rule__ElkGraphElementProperties__Group_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementProperties__Group_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group_1__1"


    // $ANTLR start "rule__ElkGraphElementProperties__Group_1__1__Impl"
    // InternalElkGraphJson.g:5300:1: rule__ElkGraphElementProperties__Group_1__1__Impl : ( ( rule__ElkGraphElementProperties__Group_1_1__0 )* ) ;
    public final void rule__ElkGraphElementProperties__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5304:1: ( ( ( rule__ElkGraphElementProperties__Group_1_1__0 )* ) )
            // InternalElkGraphJson.g:5305:1: ( ( rule__ElkGraphElementProperties__Group_1_1__0 )* )
            {
            // InternalElkGraphJson.g:5305:1: ( ( rule__ElkGraphElementProperties__Group_1_1__0 )* )
            // InternalElkGraphJson.g:5306:2: ( rule__ElkGraphElementProperties__Group_1_1__0 )*
            {
             before(grammarAccess.getElkGraphElementPropertiesAccess().getGroup_1_1()); 
            // InternalElkGraphJson.g:5307:2: ( rule__ElkGraphElementProperties__Group_1_1__0 )*
            loop56:
            do {
                int alt56=2;
                int LA56_0 = input.LA(1);

                if ( (LA56_0==59) ) {
                    int LA56_1 = input.LA(2);

                    if ( ((LA56_1>=RULE_STRING && LA56_1<=RULE_ID)) ) {
                        alt56=1;
                    }


                }


                switch (alt56) {
            	case 1 :
                    // InternalElkGraphJson.g:5307:3: rule__ElkGraphElementProperties__Group_1_1__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__ElkGraphElementProperties__Group_1_1__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop56;
                }
            } while (true);

             after(grammarAccess.getElkGraphElementPropertiesAccess().getGroup_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group_1__1__Impl"


    // $ANTLR start "rule__ElkGraphElementProperties__Group_1_1__0"
    // InternalElkGraphJson.g:5316:1: rule__ElkGraphElementProperties__Group_1_1__0 : rule__ElkGraphElementProperties__Group_1_1__0__Impl rule__ElkGraphElementProperties__Group_1_1__1 ;
    public final void rule__ElkGraphElementProperties__Group_1_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5320:1: ( rule__ElkGraphElementProperties__Group_1_1__0__Impl rule__ElkGraphElementProperties__Group_1_1__1 )
            // InternalElkGraphJson.g:5321:2: rule__ElkGraphElementProperties__Group_1_1__0__Impl rule__ElkGraphElementProperties__Group_1_1__1
            {
            pushFollow(FOLLOW_17);
            rule__ElkGraphElementProperties__Group_1_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ElkGraphElementProperties__Group_1_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group_1_1__0"


    // $ANTLR start "rule__ElkGraphElementProperties__Group_1_1__0__Impl"
    // InternalElkGraphJson.g:5328:1: rule__ElkGraphElementProperties__Group_1_1__0__Impl : ( ',' ) ;
    public final void rule__ElkGraphElementProperties__Group_1_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5332:1: ( ( ',' ) )
            // InternalElkGraphJson.g:5333:1: ( ',' )
            {
            // InternalElkGraphJson.g:5333:1: ( ',' )
            // InternalElkGraphJson.g:5334:2: ','
            {
             before(grammarAccess.getElkGraphElementPropertiesAccess().getCommaKeyword_1_1_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getElkGraphElementPropertiesAccess().getCommaKeyword_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group_1_1__0__Impl"


    // $ANTLR start "rule__ElkGraphElementProperties__Group_1_1__1"
    // InternalElkGraphJson.g:5343:1: rule__ElkGraphElementProperties__Group_1_1__1 : rule__ElkGraphElementProperties__Group_1_1__1__Impl ;
    public final void rule__ElkGraphElementProperties__Group_1_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5347:1: ( rule__ElkGraphElementProperties__Group_1_1__1__Impl )
            // InternalElkGraphJson.g:5348:2: rule__ElkGraphElementProperties__Group_1_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementProperties__Group_1_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group_1_1__1"


    // $ANTLR start "rule__ElkGraphElementProperties__Group_1_1__1__Impl"
    // InternalElkGraphJson.g:5354:1: rule__ElkGraphElementProperties__Group_1_1__1__Impl : ( ( rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1 ) ) ;
    public final void rule__ElkGraphElementProperties__Group_1_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5358:1: ( ( ( rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1 ) ) )
            // InternalElkGraphJson.g:5359:1: ( ( rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1 ) )
            {
            // InternalElkGraphJson.g:5359:1: ( ( rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1 ) )
            // InternalElkGraphJson.g:5360:2: ( rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1 )
            {
             before(grammarAccess.getElkGraphElementPropertiesAccess().getPropertiesAssignment_1_1_1()); 
            // InternalElkGraphJson.g:5361:2: ( rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1 )
            // InternalElkGraphJson.g:5361:3: rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1
            {
            pushFollow(FOLLOW_2);
            rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1();

            state._fsp--;


            }

             after(grammarAccess.getElkGraphElementPropertiesAccess().getPropertiesAssignment_1_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__Group_1_1__1__Impl"


    // $ANTLR start "rule__ShapeElement__Group_0__0"
    // InternalElkGraphJson.g:5370:1: rule__ShapeElement__Group_0__0 : rule__ShapeElement__Group_0__0__Impl rule__ShapeElement__Group_0__1 ;
    public final void rule__ShapeElement__Group_0__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5374:1: ( rule__ShapeElement__Group_0__0__Impl rule__ShapeElement__Group_0__1 )
            // InternalElkGraphJson.g:5375:2: rule__ShapeElement__Group_0__0__Impl rule__ShapeElement__Group_0__1
            {
            pushFollow(FOLLOW_8);
            rule__ShapeElement__Group_0__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_0__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_0__0"


    // $ANTLR start "rule__ShapeElement__Group_0__0__Impl"
    // InternalElkGraphJson.g:5382:1: rule__ShapeElement__Group_0__0__Impl : ( ruleKeyX ) ;
    public final void rule__ShapeElement__Group_0__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5386:1: ( ( ruleKeyX ) )
            // InternalElkGraphJson.g:5387:1: ( ruleKeyX )
            {
            // InternalElkGraphJson.g:5387:1: ( ruleKeyX )
            // InternalElkGraphJson.g:5388:2: ruleKeyX
            {
             before(grammarAccess.getShapeElementAccess().getKeyXParserRuleCall_0_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyX();

            state._fsp--;

             after(grammarAccess.getShapeElementAccess().getKeyXParserRuleCall_0_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_0__0__Impl"


    // $ANTLR start "rule__ShapeElement__Group_0__1"
    // InternalElkGraphJson.g:5397:1: rule__ShapeElement__Group_0__1 : rule__ShapeElement__Group_0__1__Impl rule__ShapeElement__Group_0__2 ;
    public final void rule__ShapeElement__Group_0__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5401:1: ( rule__ShapeElement__Group_0__1__Impl rule__ShapeElement__Group_0__2 )
            // InternalElkGraphJson.g:5402:2: rule__ShapeElement__Group_0__1__Impl rule__ShapeElement__Group_0__2
            {
            pushFollow(FOLLOW_18);
            rule__ShapeElement__Group_0__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_0__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_0__1"


    // $ANTLR start "rule__ShapeElement__Group_0__1__Impl"
    // InternalElkGraphJson.g:5409:1: rule__ShapeElement__Group_0__1__Impl : ( ':' ) ;
    public final void rule__ShapeElement__Group_0__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5413:1: ( ( ':' ) )
            // InternalElkGraphJson.g:5414:1: ( ':' )
            {
            // InternalElkGraphJson.g:5414:1: ( ':' )
            // InternalElkGraphJson.g:5415:2: ':'
            {
             before(grammarAccess.getShapeElementAccess().getColonKeyword_0_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getShapeElementAccess().getColonKeyword_0_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_0__1__Impl"


    // $ANTLR start "rule__ShapeElement__Group_0__2"
    // InternalElkGraphJson.g:5424:1: rule__ShapeElement__Group_0__2 : rule__ShapeElement__Group_0__2__Impl ;
    public final void rule__ShapeElement__Group_0__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5428:1: ( rule__ShapeElement__Group_0__2__Impl )
            // InternalElkGraphJson.g:5429:2: rule__ShapeElement__Group_0__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_0__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_0__2"


    // $ANTLR start "rule__ShapeElement__Group_0__2__Impl"
    // InternalElkGraphJson.g:5435:1: rule__ShapeElement__Group_0__2__Impl : ( ( rule__ShapeElement__XAssignment_0_2 ) ) ;
    public final void rule__ShapeElement__Group_0__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5439:1: ( ( ( rule__ShapeElement__XAssignment_0_2 ) ) )
            // InternalElkGraphJson.g:5440:1: ( ( rule__ShapeElement__XAssignment_0_2 ) )
            {
            // InternalElkGraphJson.g:5440:1: ( ( rule__ShapeElement__XAssignment_0_2 ) )
            // InternalElkGraphJson.g:5441:2: ( rule__ShapeElement__XAssignment_0_2 )
            {
             before(grammarAccess.getShapeElementAccess().getXAssignment_0_2()); 
            // InternalElkGraphJson.g:5442:2: ( rule__ShapeElement__XAssignment_0_2 )
            // InternalElkGraphJson.g:5442:3: rule__ShapeElement__XAssignment_0_2
            {
            pushFollow(FOLLOW_2);
            rule__ShapeElement__XAssignment_0_2();

            state._fsp--;


            }

             after(grammarAccess.getShapeElementAccess().getXAssignment_0_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_0__2__Impl"


    // $ANTLR start "rule__ShapeElement__Group_1__0"
    // InternalElkGraphJson.g:5451:1: rule__ShapeElement__Group_1__0 : rule__ShapeElement__Group_1__0__Impl rule__ShapeElement__Group_1__1 ;
    public final void rule__ShapeElement__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5455:1: ( rule__ShapeElement__Group_1__0__Impl rule__ShapeElement__Group_1__1 )
            // InternalElkGraphJson.g:5456:2: rule__ShapeElement__Group_1__0__Impl rule__ShapeElement__Group_1__1
            {
            pushFollow(FOLLOW_8);
            rule__ShapeElement__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_1__0"


    // $ANTLR start "rule__ShapeElement__Group_1__0__Impl"
    // InternalElkGraphJson.g:5463:1: rule__ShapeElement__Group_1__0__Impl : ( ruleKeyY ) ;
    public final void rule__ShapeElement__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5467:1: ( ( ruleKeyY ) )
            // InternalElkGraphJson.g:5468:1: ( ruleKeyY )
            {
            // InternalElkGraphJson.g:5468:1: ( ruleKeyY )
            // InternalElkGraphJson.g:5469:2: ruleKeyY
            {
             before(grammarAccess.getShapeElementAccess().getKeyYParserRuleCall_1_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyY();

            state._fsp--;

             after(grammarAccess.getShapeElementAccess().getKeyYParserRuleCall_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_1__0__Impl"


    // $ANTLR start "rule__ShapeElement__Group_1__1"
    // InternalElkGraphJson.g:5478:1: rule__ShapeElement__Group_1__1 : rule__ShapeElement__Group_1__1__Impl rule__ShapeElement__Group_1__2 ;
    public final void rule__ShapeElement__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5482:1: ( rule__ShapeElement__Group_1__1__Impl rule__ShapeElement__Group_1__2 )
            // InternalElkGraphJson.g:5483:2: rule__ShapeElement__Group_1__1__Impl rule__ShapeElement__Group_1__2
            {
            pushFollow(FOLLOW_18);
            rule__ShapeElement__Group_1__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_1__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_1__1"


    // $ANTLR start "rule__ShapeElement__Group_1__1__Impl"
    // InternalElkGraphJson.g:5490:1: rule__ShapeElement__Group_1__1__Impl : ( ':' ) ;
    public final void rule__ShapeElement__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5494:1: ( ( ':' ) )
            // InternalElkGraphJson.g:5495:1: ( ':' )
            {
            // InternalElkGraphJson.g:5495:1: ( ':' )
            // InternalElkGraphJson.g:5496:2: ':'
            {
             before(grammarAccess.getShapeElementAccess().getColonKeyword_1_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getShapeElementAccess().getColonKeyword_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_1__1__Impl"


    // $ANTLR start "rule__ShapeElement__Group_1__2"
    // InternalElkGraphJson.g:5505:1: rule__ShapeElement__Group_1__2 : rule__ShapeElement__Group_1__2__Impl ;
    public final void rule__ShapeElement__Group_1__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5509:1: ( rule__ShapeElement__Group_1__2__Impl )
            // InternalElkGraphJson.g:5510:2: rule__ShapeElement__Group_1__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_1__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_1__2"


    // $ANTLR start "rule__ShapeElement__Group_1__2__Impl"
    // InternalElkGraphJson.g:5516:1: rule__ShapeElement__Group_1__2__Impl : ( ( rule__ShapeElement__YAssignment_1_2 ) ) ;
    public final void rule__ShapeElement__Group_1__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5520:1: ( ( ( rule__ShapeElement__YAssignment_1_2 ) ) )
            // InternalElkGraphJson.g:5521:1: ( ( rule__ShapeElement__YAssignment_1_2 ) )
            {
            // InternalElkGraphJson.g:5521:1: ( ( rule__ShapeElement__YAssignment_1_2 ) )
            // InternalElkGraphJson.g:5522:2: ( rule__ShapeElement__YAssignment_1_2 )
            {
             before(grammarAccess.getShapeElementAccess().getYAssignment_1_2()); 
            // InternalElkGraphJson.g:5523:2: ( rule__ShapeElement__YAssignment_1_2 )
            // InternalElkGraphJson.g:5523:3: rule__ShapeElement__YAssignment_1_2
            {
            pushFollow(FOLLOW_2);
            rule__ShapeElement__YAssignment_1_2();

            state._fsp--;


            }

             after(grammarAccess.getShapeElementAccess().getYAssignment_1_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_1__2__Impl"


    // $ANTLR start "rule__ShapeElement__Group_2__0"
    // InternalElkGraphJson.g:5532:1: rule__ShapeElement__Group_2__0 : rule__ShapeElement__Group_2__0__Impl rule__ShapeElement__Group_2__1 ;
    public final void rule__ShapeElement__Group_2__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5536:1: ( rule__ShapeElement__Group_2__0__Impl rule__ShapeElement__Group_2__1 )
            // InternalElkGraphJson.g:5537:2: rule__ShapeElement__Group_2__0__Impl rule__ShapeElement__Group_2__1
            {
            pushFollow(FOLLOW_8);
            rule__ShapeElement__Group_2__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_2__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_2__0"


    // $ANTLR start "rule__ShapeElement__Group_2__0__Impl"
    // InternalElkGraphJson.g:5544:1: rule__ShapeElement__Group_2__0__Impl : ( ruleKeyWidth ) ;
    public final void rule__ShapeElement__Group_2__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5548:1: ( ( ruleKeyWidth ) )
            // InternalElkGraphJson.g:5549:1: ( ruleKeyWidth )
            {
            // InternalElkGraphJson.g:5549:1: ( ruleKeyWidth )
            // InternalElkGraphJson.g:5550:2: ruleKeyWidth
            {
             before(grammarAccess.getShapeElementAccess().getKeyWidthParserRuleCall_2_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyWidth();

            state._fsp--;

             after(grammarAccess.getShapeElementAccess().getKeyWidthParserRuleCall_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_2__0__Impl"


    // $ANTLR start "rule__ShapeElement__Group_2__1"
    // InternalElkGraphJson.g:5559:1: rule__ShapeElement__Group_2__1 : rule__ShapeElement__Group_2__1__Impl rule__ShapeElement__Group_2__2 ;
    public final void rule__ShapeElement__Group_2__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5563:1: ( rule__ShapeElement__Group_2__1__Impl rule__ShapeElement__Group_2__2 )
            // InternalElkGraphJson.g:5564:2: rule__ShapeElement__Group_2__1__Impl rule__ShapeElement__Group_2__2
            {
            pushFollow(FOLLOW_18);
            rule__ShapeElement__Group_2__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_2__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_2__1"


    // $ANTLR start "rule__ShapeElement__Group_2__1__Impl"
    // InternalElkGraphJson.g:5571:1: rule__ShapeElement__Group_2__1__Impl : ( ':' ) ;
    public final void rule__ShapeElement__Group_2__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5575:1: ( ( ':' ) )
            // InternalElkGraphJson.g:5576:1: ( ':' )
            {
            // InternalElkGraphJson.g:5576:1: ( ':' )
            // InternalElkGraphJson.g:5577:2: ':'
            {
             before(grammarAccess.getShapeElementAccess().getColonKeyword_2_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getShapeElementAccess().getColonKeyword_2_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_2__1__Impl"


    // $ANTLR start "rule__ShapeElement__Group_2__2"
    // InternalElkGraphJson.g:5586:1: rule__ShapeElement__Group_2__2 : rule__ShapeElement__Group_2__2__Impl ;
    public final void rule__ShapeElement__Group_2__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5590:1: ( rule__ShapeElement__Group_2__2__Impl )
            // InternalElkGraphJson.g:5591:2: rule__ShapeElement__Group_2__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_2__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_2__2"


    // $ANTLR start "rule__ShapeElement__Group_2__2__Impl"
    // InternalElkGraphJson.g:5597:1: rule__ShapeElement__Group_2__2__Impl : ( ( rule__ShapeElement__WidthAssignment_2_2 ) ) ;
    public final void rule__ShapeElement__Group_2__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5601:1: ( ( ( rule__ShapeElement__WidthAssignment_2_2 ) ) )
            // InternalElkGraphJson.g:5602:1: ( ( rule__ShapeElement__WidthAssignment_2_2 ) )
            {
            // InternalElkGraphJson.g:5602:1: ( ( rule__ShapeElement__WidthAssignment_2_2 ) )
            // InternalElkGraphJson.g:5603:2: ( rule__ShapeElement__WidthAssignment_2_2 )
            {
             before(grammarAccess.getShapeElementAccess().getWidthAssignment_2_2()); 
            // InternalElkGraphJson.g:5604:2: ( rule__ShapeElement__WidthAssignment_2_2 )
            // InternalElkGraphJson.g:5604:3: rule__ShapeElement__WidthAssignment_2_2
            {
            pushFollow(FOLLOW_2);
            rule__ShapeElement__WidthAssignment_2_2();

            state._fsp--;


            }

             after(grammarAccess.getShapeElementAccess().getWidthAssignment_2_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_2__2__Impl"


    // $ANTLR start "rule__ShapeElement__Group_3__0"
    // InternalElkGraphJson.g:5613:1: rule__ShapeElement__Group_3__0 : rule__ShapeElement__Group_3__0__Impl rule__ShapeElement__Group_3__1 ;
    public final void rule__ShapeElement__Group_3__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5617:1: ( rule__ShapeElement__Group_3__0__Impl rule__ShapeElement__Group_3__1 )
            // InternalElkGraphJson.g:5618:2: rule__ShapeElement__Group_3__0__Impl rule__ShapeElement__Group_3__1
            {
            pushFollow(FOLLOW_8);
            rule__ShapeElement__Group_3__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_3__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_3__0"


    // $ANTLR start "rule__ShapeElement__Group_3__0__Impl"
    // InternalElkGraphJson.g:5625:1: rule__ShapeElement__Group_3__0__Impl : ( ruleKeyHeight ) ;
    public final void rule__ShapeElement__Group_3__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5629:1: ( ( ruleKeyHeight ) )
            // InternalElkGraphJson.g:5630:1: ( ruleKeyHeight )
            {
            // InternalElkGraphJson.g:5630:1: ( ruleKeyHeight )
            // InternalElkGraphJson.g:5631:2: ruleKeyHeight
            {
             before(grammarAccess.getShapeElementAccess().getKeyHeightParserRuleCall_3_0()); 
            pushFollow(FOLLOW_2);
            ruleKeyHeight();

            state._fsp--;

             after(grammarAccess.getShapeElementAccess().getKeyHeightParserRuleCall_3_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_3__0__Impl"


    // $ANTLR start "rule__ShapeElement__Group_3__1"
    // InternalElkGraphJson.g:5640:1: rule__ShapeElement__Group_3__1 : rule__ShapeElement__Group_3__1__Impl rule__ShapeElement__Group_3__2 ;
    public final void rule__ShapeElement__Group_3__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5644:1: ( rule__ShapeElement__Group_3__1__Impl rule__ShapeElement__Group_3__2 )
            // InternalElkGraphJson.g:5645:2: rule__ShapeElement__Group_3__1__Impl rule__ShapeElement__Group_3__2
            {
            pushFollow(FOLLOW_18);
            rule__ShapeElement__Group_3__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_3__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_3__1"


    // $ANTLR start "rule__ShapeElement__Group_3__1__Impl"
    // InternalElkGraphJson.g:5652:1: rule__ShapeElement__Group_3__1__Impl : ( ':' ) ;
    public final void rule__ShapeElement__Group_3__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5656:1: ( ( ':' ) )
            // InternalElkGraphJson.g:5657:1: ( ':' )
            {
            // InternalElkGraphJson.g:5657:1: ( ':' )
            // InternalElkGraphJson.g:5658:2: ':'
            {
             before(grammarAccess.getShapeElementAccess().getColonKeyword_3_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getShapeElementAccess().getColonKeyword_3_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_3__1__Impl"


    // $ANTLR start "rule__ShapeElement__Group_3__2"
    // InternalElkGraphJson.g:5667:1: rule__ShapeElement__Group_3__2 : rule__ShapeElement__Group_3__2__Impl ;
    public final void rule__ShapeElement__Group_3__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5671:1: ( rule__ShapeElement__Group_3__2__Impl )
            // InternalElkGraphJson.g:5672:2: rule__ShapeElement__Group_3__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ShapeElement__Group_3__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_3__2"


    // $ANTLR start "rule__ShapeElement__Group_3__2__Impl"
    // InternalElkGraphJson.g:5678:1: rule__ShapeElement__Group_3__2__Impl : ( ( rule__ShapeElement__HeightAssignment_3_2 ) ) ;
    public final void rule__ShapeElement__Group_3__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5682:1: ( ( ( rule__ShapeElement__HeightAssignment_3_2 ) ) )
            // InternalElkGraphJson.g:5683:1: ( ( rule__ShapeElement__HeightAssignment_3_2 ) )
            {
            // InternalElkGraphJson.g:5683:1: ( ( rule__ShapeElement__HeightAssignment_3_2 ) )
            // InternalElkGraphJson.g:5684:2: ( rule__ShapeElement__HeightAssignment_3_2 )
            {
             before(grammarAccess.getShapeElementAccess().getHeightAssignment_3_2()); 
            // InternalElkGraphJson.g:5685:2: ( rule__ShapeElement__HeightAssignment_3_2 )
            // InternalElkGraphJson.g:5685:3: rule__ShapeElement__HeightAssignment_3_2
            {
            pushFollow(FOLLOW_2);
            rule__ShapeElement__HeightAssignment_3_2();

            state._fsp--;


            }

             after(grammarAccess.getShapeElementAccess().getHeightAssignment_3_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__Group_3__2__Impl"


    // $ANTLR start "rule__Property__Group__0"
    // InternalElkGraphJson.g:5694:1: rule__Property__Group__0 : rule__Property__Group__0__Impl rule__Property__Group__1 ;
    public final void rule__Property__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5698:1: ( rule__Property__Group__0__Impl rule__Property__Group__1 )
            // InternalElkGraphJson.g:5699:2: rule__Property__Group__0__Impl rule__Property__Group__1
            {
            pushFollow(FOLLOW_8);
            rule__Property__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__Property__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__Group__0"


    // $ANTLR start "rule__Property__Group__0__Impl"
    // InternalElkGraphJson.g:5706:1: rule__Property__Group__0__Impl : ( ( rule__Property__KeyAssignment_0 ) ) ;
    public final void rule__Property__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5710:1: ( ( ( rule__Property__KeyAssignment_0 ) ) )
            // InternalElkGraphJson.g:5711:1: ( ( rule__Property__KeyAssignment_0 ) )
            {
            // InternalElkGraphJson.g:5711:1: ( ( rule__Property__KeyAssignment_0 ) )
            // InternalElkGraphJson.g:5712:2: ( rule__Property__KeyAssignment_0 )
            {
             before(grammarAccess.getPropertyAccess().getKeyAssignment_0()); 
            // InternalElkGraphJson.g:5713:2: ( rule__Property__KeyAssignment_0 )
            // InternalElkGraphJson.g:5713:3: rule__Property__KeyAssignment_0
            {
            pushFollow(FOLLOW_2);
            rule__Property__KeyAssignment_0();

            state._fsp--;


            }

             after(grammarAccess.getPropertyAccess().getKeyAssignment_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__Group__0__Impl"


    // $ANTLR start "rule__Property__Group__1"
    // InternalElkGraphJson.g:5721:1: rule__Property__Group__1 : rule__Property__Group__1__Impl rule__Property__Group__2 ;
    public final void rule__Property__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5725:1: ( rule__Property__Group__1__Impl rule__Property__Group__2 )
            // InternalElkGraphJson.g:5726:2: rule__Property__Group__1__Impl rule__Property__Group__2
            {
            pushFollow(FOLLOW_19);
            rule__Property__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__Property__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__Group__1"


    // $ANTLR start "rule__Property__Group__1__Impl"
    // InternalElkGraphJson.g:5733:1: rule__Property__Group__1__Impl : ( ':' ) ;
    public final void rule__Property__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5737:1: ( ( ':' ) )
            // InternalElkGraphJson.g:5738:1: ( ':' )
            {
            // InternalElkGraphJson.g:5738:1: ( ':' )
            // InternalElkGraphJson.g:5739:2: ':'
            {
             before(grammarAccess.getPropertyAccess().getColonKeyword_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getPropertyAccess().getColonKeyword_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__Group__1__Impl"


    // $ANTLR start "rule__Property__Group__2"
    // InternalElkGraphJson.g:5748:1: rule__Property__Group__2 : rule__Property__Group__2__Impl ;
    public final void rule__Property__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5752:1: ( rule__Property__Group__2__Impl )
            // InternalElkGraphJson.g:5753:2: rule__Property__Group__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__Property__Group__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__Group__2"


    // $ANTLR start "rule__Property__Group__2__Impl"
    // InternalElkGraphJson.g:5759:1: rule__Property__Group__2__Impl : ( ( rule__Property__Alternatives_2 ) ) ;
    public final void rule__Property__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5763:1: ( ( ( rule__Property__Alternatives_2 ) ) )
            // InternalElkGraphJson.g:5764:1: ( ( rule__Property__Alternatives_2 ) )
            {
            // InternalElkGraphJson.g:5764:1: ( ( rule__Property__Alternatives_2 ) )
            // InternalElkGraphJson.g:5765:2: ( rule__Property__Alternatives_2 )
            {
             before(grammarAccess.getPropertyAccess().getAlternatives_2()); 
            // InternalElkGraphJson.g:5766:2: ( rule__Property__Alternatives_2 )
            // InternalElkGraphJson.g:5766:3: rule__Property__Alternatives_2
            {
            pushFollow(FOLLOW_2);
            rule__Property__Alternatives_2();

            state._fsp--;


            }

             after(grammarAccess.getPropertyAccess().getAlternatives_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__Group__2__Impl"


    // $ANTLR start "rule__JsonObject__Group__0"
    // InternalElkGraphJson.g:5775:1: rule__JsonObject__Group__0 : rule__JsonObject__Group__0__Impl rule__JsonObject__Group__1 ;
    public final void rule__JsonObject__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5779:1: ( rule__JsonObject__Group__0__Impl rule__JsonObject__Group__1 )
            // InternalElkGraphJson.g:5780:2: rule__JsonObject__Group__0__Impl rule__JsonObject__Group__1
            {
            pushFollow(FOLLOW_4);
            rule__JsonObject__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonObject__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group__0"


    // $ANTLR start "rule__JsonObject__Group__0__Impl"
    // InternalElkGraphJson.g:5787:1: rule__JsonObject__Group__0__Impl : ( '{' ) ;
    public final void rule__JsonObject__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5791:1: ( ( '{' ) )
            // InternalElkGraphJson.g:5792:1: ( '{' )
            {
            // InternalElkGraphJson.g:5792:1: ( '{' )
            // InternalElkGraphJson.g:5793:2: '{'
            {
             before(grammarAccess.getJsonObjectAccess().getLeftCurlyBracketKeyword_0()); 
            match(input,58,FOLLOW_2); 
             after(grammarAccess.getJsonObjectAccess().getLeftCurlyBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group__0__Impl"


    // $ANTLR start "rule__JsonObject__Group__1"
    // InternalElkGraphJson.g:5802:1: rule__JsonObject__Group__1 : rule__JsonObject__Group__1__Impl rule__JsonObject__Group__2 ;
    public final void rule__JsonObject__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5806:1: ( rule__JsonObject__Group__1__Impl rule__JsonObject__Group__2 )
            // InternalElkGraphJson.g:5807:2: rule__JsonObject__Group__1__Impl rule__JsonObject__Group__2
            {
            pushFollow(FOLLOW_4);
            rule__JsonObject__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonObject__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group__1"


    // $ANTLR start "rule__JsonObject__Group__1__Impl"
    // InternalElkGraphJson.g:5814:1: rule__JsonObject__Group__1__Impl : ( ( rule__JsonObject__Group_1__0 )? ) ;
    public final void rule__JsonObject__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5818:1: ( ( ( rule__JsonObject__Group_1__0 )? ) )
            // InternalElkGraphJson.g:5819:1: ( ( rule__JsonObject__Group_1__0 )? )
            {
            // InternalElkGraphJson.g:5819:1: ( ( rule__JsonObject__Group_1__0 )? )
            // InternalElkGraphJson.g:5820:2: ( rule__JsonObject__Group_1__0 )?
            {
             before(grammarAccess.getJsonObjectAccess().getGroup_1()); 
            // InternalElkGraphJson.g:5821:2: ( rule__JsonObject__Group_1__0 )?
            int alt57=2;
            int LA57_0 = input.LA(1);

            if ( ((LA57_0>=RULE_STRING && LA57_0<=RULE_ID)) ) {
                alt57=1;
            }
            switch (alt57) {
                case 1 :
                    // InternalElkGraphJson.g:5821:3: rule__JsonObject__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__JsonObject__Group_1__0();

                    state._fsp--;


                    }
                    break;

            }

             after(grammarAccess.getJsonObjectAccess().getGroup_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group__1__Impl"


    // $ANTLR start "rule__JsonObject__Group__2"
    // InternalElkGraphJson.g:5829:1: rule__JsonObject__Group__2 : rule__JsonObject__Group__2__Impl rule__JsonObject__Group__3 ;
    public final void rule__JsonObject__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5833:1: ( rule__JsonObject__Group__2__Impl rule__JsonObject__Group__3 )
            // InternalElkGraphJson.g:5834:2: rule__JsonObject__Group__2__Impl rule__JsonObject__Group__3
            {
            pushFollow(FOLLOW_4);
            rule__JsonObject__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonObject__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group__2"


    // $ANTLR start "rule__JsonObject__Group__2__Impl"
    // InternalElkGraphJson.g:5841:1: rule__JsonObject__Group__2__Impl : ( ( ',' )? ) ;
    public final void rule__JsonObject__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5845:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:5846:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:5846:1: ( ( ',' )? )
            // InternalElkGraphJson.g:5847:2: ( ',' )?
            {
             before(grammarAccess.getJsonObjectAccess().getCommaKeyword_2()); 
            // InternalElkGraphJson.g:5848:2: ( ',' )?
            int alt58=2;
            int LA58_0 = input.LA(1);

            if ( (LA58_0==59) ) {
                alt58=1;
            }
            switch (alt58) {
                case 1 :
                    // InternalElkGraphJson.g:5848:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getJsonObjectAccess().getCommaKeyword_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group__2__Impl"


    // $ANTLR start "rule__JsonObject__Group__3"
    // InternalElkGraphJson.g:5856:1: rule__JsonObject__Group__3 : rule__JsonObject__Group__3__Impl ;
    public final void rule__JsonObject__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5860:1: ( rule__JsonObject__Group__3__Impl )
            // InternalElkGraphJson.g:5861:2: rule__JsonObject__Group__3__Impl
            {
            pushFollow(FOLLOW_2);
            rule__JsonObject__Group__3__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group__3"


    // $ANTLR start "rule__JsonObject__Group__3__Impl"
    // InternalElkGraphJson.g:5867:1: rule__JsonObject__Group__3__Impl : ( '}' ) ;
    public final void rule__JsonObject__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5871:1: ( ( '}' ) )
            // InternalElkGraphJson.g:5872:1: ( '}' )
            {
            // InternalElkGraphJson.g:5872:1: ( '}' )
            // InternalElkGraphJson.g:5873:2: '}'
            {
             before(grammarAccess.getJsonObjectAccess().getRightCurlyBracketKeyword_3()); 
            match(input,60,FOLLOW_2); 
             after(grammarAccess.getJsonObjectAccess().getRightCurlyBracketKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group__3__Impl"


    // $ANTLR start "rule__JsonObject__Group_1__0"
    // InternalElkGraphJson.g:5883:1: rule__JsonObject__Group_1__0 : rule__JsonObject__Group_1__0__Impl rule__JsonObject__Group_1__1 ;
    public final void rule__JsonObject__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5887:1: ( rule__JsonObject__Group_1__0__Impl rule__JsonObject__Group_1__1 )
            // InternalElkGraphJson.g:5888:2: rule__JsonObject__Group_1__0__Impl rule__JsonObject__Group_1__1
            {
            pushFollow(FOLLOW_5);
            rule__JsonObject__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonObject__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group_1__0"


    // $ANTLR start "rule__JsonObject__Group_1__0__Impl"
    // InternalElkGraphJson.g:5895:1: rule__JsonObject__Group_1__0__Impl : ( ruleJsonMember ) ;
    public final void rule__JsonObject__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5899:1: ( ( ruleJsonMember ) )
            // InternalElkGraphJson.g:5900:1: ( ruleJsonMember )
            {
            // InternalElkGraphJson.g:5900:1: ( ruleJsonMember )
            // InternalElkGraphJson.g:5901:2: ruleJsonMember
            {
             before(grammarAccess.getJsonObjectAccess().getJsonMemberParserRuleCall_1_0()); 
            pushFollow(FOLLOW_2);
            ruleJsonMember();

            state._fsp--;

             after(grammarAccess.getJsonObjectAccess().getJsonMemberParserRuleCall_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group_1__0__Impl"


    // $ANTLR start "rule__JsonObject__Group_1__1"
    // InternalElkGraphJson.g:5910:1: rule__JsonObject__Group_1__1 : rule__JsonObject__Group_1__1__Impl ;
    public final void rule__JsonObject__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5914:1: ( rule__JsonObject__Group_1__1__Impl )
            // InternalElkGraphJson.g:5915:2: rule__JsonObject__Group_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__JsonObject__Group_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group_1__1"


    // $ANTLR start "rule__JsonObject__Group_1__1__Impl"
    // InternalElkGraphJson.g:5921:1: rule__JsonObject__Group_1__1__Impl : ( ( rule__JsonObject__Group_1_1__0 )* ) ;
    public final void rule__JsonObject__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5925:1: ( ( ( rule__JsonObject__Group_1_1__0 )* ) )
            // InternalElkGraphJson.g:5926:1: ( ( rule__JsonObject__Group_1_1__0 )* )
            {
            // InternalElkGraphJson.g:5926:1: ( ( rule__JsonObject__Group_1_1__0 )* )
            // InternalElkGraphJson.g:5927:2: ( rule__JsonObject__Group_1_1__0 )*
            {
             before(grammarAccess.getJsonObjectAccess().getGroup_1_1()); 
            // InternalElkGraphJson.g:5928:2: ( rule__JsonObject__Group_1_1__0 )*
            loop59:
            do {
                int alt59=2;
                int LA59_0 = input.LA(1);

                if ( (LA59_0==59) ) {
                    int LA59_1 = input.LA(2);

                    if ( ((LA59_1>=RULE_STRING && LA59_1<=RULE_ID)) ) {
                        alt59=1;
                    }


                }


                switch (alt59) {
            	case 1 :
                    // InternalElkGraphJson.g:5928:3: rule__JsonObject__Group_1_1__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__JsonObject__Group_1_1__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop59;
                }
            } while (true);

             after(grammarAccess.getJsonObjectAccess().getGroup_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group_1__1__Impl"


    // $ANTLR start "rule__JsonObject__Group_1_1__0"
    // InternalElkGraphJson.g:5937:1: rule__JsonObject__Group_1_1__0 : rule__JsonObject__Group_1_1__0__Impl rule__JsonObject__Group_1_1__1 ;
    public final void rule__JsonObject__Group_1_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5941:1: ( rule__JsonObject__Group_1_1__0__Impl rule__JsonObject__Group_1_1__1 )
            // InternalElkGraphJson.g:5942:2: rule__JsonObject__Group_1_1__0__Impl rule__JsonObject__Group_1_1__1
            {
            pushFollow(FOLLOW_7);
            rule__JsonObject__Group_1_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonObject__Group_1_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group_1_1__0"


    // $ANTLR start "rule__JsonObject__Group_1_1__0__Impl"
    // InternalElkGraphJson.g:5949:1: rule__JsonObject__Group_1_1__0__Impl : ( ',' ) ;
    public final void rule__JsonObject__Group_1_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5953:1: ( ( ',' ) )
            // InternalElkGraphJson.g:5954:1: ( ',' )
            {
            // InternalElkGraphJson.g:5954:1: ( ',' )
            // InternalElkGraphJson.g:5955:2: ','
            {
             before(grammarAccess.getJsonObjectAccess().getCommaKeyword_1_1_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getJsonObjectAccess().getCommaKeyword_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group_1_1__0__Impl"


    // $ANTLR start "rule__JsonObject__Group_1_1__1"
    // InternalElkGraphJson.g:5964:1: rule__JsonObject__Group_1_1__1 : rule__JsonObject__Group_1_1__1__Impl ;
    public final void rule__JsonObject__Group_1_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5968:1: ( rule__JsonObject__Group_1_1__1__Impl )
            // InternalElkGraphJson.g:5969:2: rule__JsonObject__Group_1_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__JsonObject__Group_1_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group_1_1__1"


    // $ANTLR start "rule__JsonObject__Group_1_1__1__Impl"
    // InternalElkGraphJson.g:5975:1: rule__JsonObject__Group_1_1__1__Impl : ( ruleJsonMember ) ;
    public final void rule__JsonObject__Group_1_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5979:1: ( ( ruleJsonMember ) )
            // InternalElkGraphJson.g:5980:1: ( ruleJsonMember )
            {
            // InternalElkGraphJson.g:5980:1: ( ruleJsonMember )
            // InternalElkGraphJson.g:5981:2: ruleJsonMember
            {
             before(grammarAccess.getJsonObjectAccess().getJsonMemberParserRuleCall_1_1_1()); 
            pushFollow(FOLLOW_2);
            ruleJsonMember();

            state._fsp--;

             after(grammarAccess.getJsonObjectAccess().getJsonMemberParserRuleCall_1_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonObject__Group_1_1__1__Impl"


    // $ANTLR start "rule__JsonArray__Group__0"
    // InternalElkGraphJson.g:5991:1: rule__JsonArray__Group__0 : rule__JsonArray__Group__0__Impl rule__JsonArray__Group__1 ;
    public final void rule__JsonArray__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:5995:1: ( rule__JsonArray__Group__0__Impl rule__JsonArray__Group__1 )
            // InternalElkGraphJson.g:5996:2: rule__JsonArray__Group__0__Impl rule__JsonArray__Group__1
            {
            pushFollow(FOLLOW_20);
            rule__JsonArray__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonArray__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group__0"


    // $ANTLR start "rule__JsonArray__Group__0__Impl"
    // InternalElkGraphJson.g:6003:1: rule__JsonArray__Group__0__Impl : ( '[' ) ;
    public final void rule__JsonArray__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6007:1: ( ( '[' ) )
            // InternalElkGraphJson.g:6008:1: ( '[' )
            {
            // InternalElkGraphJson.g:6008:1: ( '[' )
            // InternalElkGraphJson.g:6009:2: '['
            {
             before(grammarAccess.getJsonArrayAccess().getLeftSquareBracketKeyword_0()); 
            match(input,62,FOLLOW_2); 
             after(grammarAccess.getJsonArrayAccess().getLeftSquareBracketKeyword_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group__0__Impl"


    // $ANTLR start "rule__JsonArray__Group__1"
    // InternalElkGraphJson.g:6018:1: rule__JsonArray__Group__1 : rule__JsonArray__Group__1__Impl rule__JsonArray__Group__2 ;
    public final void rule__JsonArray__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6022:1: ( rule__JsonArray__Group__1__Impl rule__JsonArray__Group__2 )
            // InternalElkGraphJson.g:6023:2: rule__JsonArray__Group__1__Impl rule__JsonArray__Group__2
            {
            pushFollow(FOLLOW_20);
            rule__JsonArray__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonArray__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group__1"


    // $ANTLR start "rule__JsonArray__Group__1__Impl"
    // InternalElkGraphJson.g:6030:1: rule__JsonArray__Group__1__Impl : ( ( rule__JsonArray__Group_1__0 )? ) ;
    public final void rule__JsonArray__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6034:1: ( ( ( rule__JsonArray__Group_1__0 )? ) )
            // InternalElkGraphJson.g:6035:1: ( ( rule__JsonArray__Group_1__0 )? )
            {
            // InternalElkGraphJson.g:6035:1: ( ( rule__JsonArray__Group_1__0 )? )
            // InternalElkGraphJson.g:6036:2: ( rule__JsonArray__Group_1__0 )?
            {
             before(grammarAccess.getJsonArrayAccess().getGroup_1()); 
            // InternalElkGraphJson.g:6037:2: ( rule__JsonArray__Group_1__0 )?
            int alt60=2;
            int LA60_0 = input.LA(1);

            if ( (LA60_0==RULE_STRING||(LA60_0>=RULE_SIGNED_INT && LA60_0<=RULE_FLOAT)||(LA60_0>=13 && LA60_0<=15)||LA60_0==58||LA60_0==62) ) {
                alt60=1;
            }
            switch (alt60) {
                case 1 :
                    // InternalElkGraphJson.g:6037:3: rule__JsonArray__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__JsonArray__Group_1__0();

                    state._fsp--;


                    }
                    break;

            }

             after(grammarAccess.getJsonArrayAccess().getGroup_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group__1__Impl"


    // $ANTLR start "rule__JsonArray__Group__2"
    // InternalElkGraphJson.g:6045:1: rule__JsonArray__Group__2 : rule__JsonArray__Group__2__Impl rule__JsonArray__Group__3 ;
    public final void rule__JsonArray__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6049:1: ( rule__JsonArray__Group__2__Impl rule__JsonArray__Group__3 )
            // InternalElkGraphJson.g:6050:2: rule__JsonArray__Group__2__Impl rule__JsonArray__Group__3
            {
            pushFollow(FOLLOW_20);
            rule__JsonArray__Group__2__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonArray__Group__3();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group__2"


    // $ANTLR start "rule__JsonArray__Group__2__Impl"
    // InternalElkGraphJson.g:6057:1: rule__JsonArray__Group__2__Impl : ( ( ',' )? ) ;
    public final void rule__JsonArray__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6061:1: ( ( ( ',' )? ) )
            // InternalElkGraphJson.g:6062:1: ( ( ',' )? )
            {
            // InternalElkGraphJson.g:6062:1: ( ( ',' )? )
            // InternalElkGraphJson.g:6063:2: ( ',' )?
            {
             before(grammarAccess.getJsonArrayAccess().getCommaKeyword_2()); 
            // InternalElkGraphJson.g:6064:2: ( ',' )?
            int alt61=2;
            int LA61_0 = input.LA(1);

            if ( (LA61_0==59) ) {
                alt61=1;
            }
            switch (alt61) {
                case 1 :
                    // InternalElkGraphJson.g:6064:3: ','
                    {
                    match(input,59,FOLLOW_2); 

                    }
                    break;

            }

             after(grammarAccess.getJsonArrayAccess().getCommaKeyword_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group__2__Impl"


    // $ANTLR start "rule__JsonArray__Group__3"
    // InternalElkGraphJson.g:6072:1: rule__JsonArray__Group__3 : rule__JsonArray__Group__3__Impl ;
    public final void rule__JsonArray__Group__3() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6076:1: ( rule__JsonArray__Group__3__Impl )
            // InternalElkGraphJson.g:6077:2: rule__JsonArray__Group__3__Impl
            {
            pushFollow(FOLLOW_2);
            rule__JsonArray__Group__3__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group__3"


    // $ANTLR start "rule__JsonArray__Group__3__Impl"
    // InternalElkGraphJson.g:6083:1: rule__JsonArray__Group__3__Impl : ( ']' ) ;
    public final void rule__JsonArray__Group__3__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6087:1: ( ( ']' ) )
            // InternalElkGraphJson.g:6088:1: ( ']' )
            {
            // InternalElkGraphJson.g:6088:1: ( ']' )
            // InternalElkGraphJson.g:6089:2: ']'
            {
             before(grammarAccess.getJsonArrayAccess().getRightSquareBracketKeyword_3()); 
            match(input,63,FOLLOW_2); 
             after(grammarAccess.getJsonArrayAccess().getRightSquareBracketKeyword_3()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group__3__Impl"


    // $ANTLR start "rule__JsonArray__Group_1__0"
    // InternalElkGraphJson.g:6099:1: rule__JsonArray__Group_1__0 : rule__JsonArray__Group_1__0__Impl rule__JsonArray__Group_1__1 ;
    public final void rule__JsonArray__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6103:1: ( rule__JsonArray__Group_1__0__Impl rule__JsonArray__Group_1__1 )
            // InternalElkGraphJson.g:6104:2: rule__JsonArray__Group_1__0__Impl rule__JsonArray__Group_1__1
            {
            pushFollow(FOLLOW_5);
            rule__JsonArray__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonArray__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group_1__0"


    // $ANTLR start "rule__JsonArray__Group_1__0__Impl"
    // InternalElkGraphJson.g:6111:1: rule__JsonArray__Group_1__0__Impl : ( ruleJsonValue ) ;
    public final void rule__JsonArray__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6115:1: ( ( ruleJsonValue ) )
            // InternalElkGraphJson.g:6116:1: ( ruleJsonValue )
            {
            // InternalElkGraphJson.g:6116:1: ( ruleJsonValue )
            // InternalElkGraphJson.g:6117:2: ruleJsonValue
            {
             before(grammarAccess.getJsonArrayAccess().getJsonValueParserRuleCall_1_0()); 
            pushFollow(FOLLOW_2);
            ruleJsonValue();

            state._fsp--;

             after(grammarAccess.getJsonArrayAccess().getJsonValueParserRuleCall_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group_1__0__Impl"


    // $ANTLR start "rule__JsonArray__Group_1__1"
    // InternalElkGraphJson.g:6126:1: rule__JsonArray__Group_1__1 : rule__JsonArray__Group_1__1__Impl ;
    public final void rule__JsonArray__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6130:1: ( rule__JsonArray__Group_1__1__Impl )
            // InternalElkGraphJson.g:6131:2: rule__JsonArray__Group_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__JsonArray__Group_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group_1__1"


    // $ANTLR start "rule__JsonArray__Group_1__1__Impl"
    // InternalElkGraphJson.g:6137:1: rule__JsonArray__Group_1__1__Impl : ( ( rule__JsonArray__Group_1_1__0 )* ) ;
    public final void rule__JsonArray__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6141:1: ( ( ( rule__JsonArray__Group_1_1__0 )* ) )
            // InternalElkGraphJson.g:6142:1: ( ( rule__JsonArray__Group_1_1__0 )* )
            {
            // InternalElkGraphJson.g:6142:1: ( ( rule__JsonArray__Group_1_1__0 )* )
            // InternalElkGraphJson.g:6143:2: ( rule__JsonArray__Group_1_1__0 )*
            {
             before(grammarAccess.getJsonArrayAccess().getGroup_1_1()); 
            // InternalElkGraphJson.g:6144:2: ( rule__JsonArray__Group_1_1__0 )*
            loop62:
            do {
                int alt62=2;
                int LA62_0 = input.LA(1);

                if ( (LA62_0==59) ) {
                    int LA62_1 = input.LA(2);

                    if ( (LA62_1==RULE_STRING||(LA62_1>=RULE_SIGNED_INT && LA62_1<=RULE_FLOAT)||(LA62_1>=13 && LA62_1<=15)||LA62_1==58||LA62_1==62) ) {
                        alt62=1;
                    }


                }


                switch (alt62) {
            	case 1 :
                    // InternalElkGraphJson.g:6144:3: rule__JsonArray__Group_1_1__0
            	    {
            	    pushFollow(FOLLOW_6);
            	    rule__JsonArray__Group_1_1__0();

            	    state._fsp--;


            	    }
            	    break;

            	default :
                    break loop62;
                }
            } while (true);

             after(grammarAccess.getJsonArrayAccess().getGroup_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group_1__1__Impl"


    // $ANTLR start "rule__JsonArray__Group_1_1__0"
    // InternalElkGraphJson.g:6153:1: rule__JsonArray__Group_1_1__0 : rule__JsonArray__Group_1_1__0__Impl rule__JsonArray__Group_1_1__1 ;
    public final void rule__JsonArray__Group_1_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6157:1: ( rule__JsonArray__Group_1_1__0__Impl rule__JsonArray__Group_1_1__1 )
            // InternalElkGraphJson.g:6158:2: rule__JsonArray__Group_1_1__0__Impl rule__JsonArray__Group_1_1__1
            {
            pushFollow(FOLLOW_21);
            rule__JsonArray__Group_1_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonArray__Group_1_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group_1_1__0"


    // $ANTLR start "rule__JsonArray__Group_1_1__0__Impl"
    // InternalElkGraphJson.g:6165:1: rule__JsonArray__Group_1_1__0__Impl : ( ',' ) ;
    public final void rule__JsonArray__Group_1_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6169:1: ( ( ',' ) )
            // InternalElkGraphJson.g:6170:1: ( ',' )
            {
            // InternalElkGraphJson.g:6170:1: ( ',' )
            // InternalElkGraphJson.g:6171:2: ','
            {
             before(grammarAccess.getJsonArrayAccess().getCommaKeyword_1_1_0()); 
            match(input,59,FOLLOW_2); 
             after(grammarAccess.getJsonArrayAccess().getCommaKeyword_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group_1_1__0__Impl"


    // $ANTLR start "rule__JsonArray__Group_1_1__1"
    // InternalElkGraphJson.g:6180:1: rule__JsonArray__Group_1_1__1 : rule__JsonArray__Group_1_1__1__Impl ;
    public final void rule__JsonArray__Group_1_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6184:1: ( rule__JsonArray__Group_1_1__1__Impl )
            // InternalElkGraphJson.g:6185:2: rule__JsonArray__Group_1_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__JsonArray__Group_1_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group_1_1__1"


    // $ANTLR start "rule__JsonArray__Group_1_1__1__Impl"
    // InternalElkGraphJson.g:6191:1: rule__JsonArray__Group_1_1__1__Impl : ( ruleJsonValue ) ;
    public final void rule__JsonArray__Group_1_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6195:1: ( ( ruleJsonValue ) )
            // InternalElkGraphJson.g:6196:1: ( ruleJsonValue )
            {
            // InternalElkGraphJson.g:6196:1: ( ruleJsonValue )
            // InternalElkGraphJson.g:6197:2: ruleJsonValue
            {
             before(grammarAccess.getJsonArrayAccess().getJsonValueParserRuleCall_1_1_1()); 
            pushFollow(FOLLOW_2);
            ruleJsonValue();

            state._fsp--;

             after(grammarAccess.getJsonArrayAccess().getJsonValueParserRuleCall_1_1_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonArray__Group_1_1__1__Impl"


    // $ANTLR start "rule__JsonMember__Group__0"
    // InternalElkGraphJson.g:6207:1: rule__JsonMember__Group__0 : rule__JsonMember__Group__0__Impl rule__JsonMember__Group__1 ;
    public final void rule__JsonMember__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6211:1: ( rule__JsonMember__Group__0__Impl rule__JsonMember__Group__1 )
            // InternalElkGraphJson.g:6212:2: rule__JsonMember__Group__0__Impl rule__JsonMember__Group__1
            {
            pushFollow(FOLLOW_8);
            rule__JsonMember__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonMember__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonMember__Group__0"


    // $ANTLR start "rule__JsonMember__Group__0__Impl"
    // InternalElkGraphJson.g:6219:1: rule__JsonMember__Group__0__Impl : ( ( rule__JsonMember__Alternatives_0 ) ) ;
    public final void rule__JsonMember__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6223:1: ( ( ( rule__JsonMember__Alternatives_0 ) ) )
            // InternalElkGraphJson.g:6224:1: ( ( rule__JsonMember__Alternatives_0 ) )
            {
            // InternalElkGraphJson.g:6224:1: ( ( rule__JsonMember__Alternatives_0 ) )
            // InternalElkGraphJson.g:6225:2: ( rule__JsonMember__Alternatives_0 )
            {
             before(grammarAccess.getJsonMemberAccess().getAlternatives_0()); 
            // InternalElkGraphJson.g:6226:2: ( rule__JsonMember__Alternatives_0 )
            // InternalElkGraphJson.g:6226:3: rule__JsonMember__Alternatives_0
            {
            pushFollow(FOLLOW_2);
            rule__JsonMember__Alternatives_0();

            state._fsp--;


            }

             after(grammarAccess.getJsonMemberAccess().getAlternatives_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonMember__Group__0__Impl"


    // $ANTLR start "rule__JsonMember__Group__1"
    // InternalElkGraphJson.g:6234:1: rule__JsonMember__Group__1 : rule__JsonMember__Group__1__Impl rule__JsonMember__Group__2 ;
    public final void rule__JsonMember__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6238:1: ( rule__JsonMember__Group__1__Impl rule__JsonMember__Group__2 )
            // InternalElkGraphJson.g:6239:2: rule__JsonMember__Group__1__Impl rule__JsonMember__Group__2
            {
            pushFollow(FOLLOW_21);
            rule__JsonMember__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__JsonMember__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonMember__Group__1"


    // $ANTLR start "rule__JsonMember__Group__1__Impl"
    // InternalElkGraphJson.g:6246:1: rule__JsonMember__Group__1__Impl : ( ':' ) ;
    public final void rule__JsonMember__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6250:1: ( ( ':' ) )
            // InternalElkGraphJson.g:6251:1: ( ':' )
            {
            // InternalElkGraphJson.g:6251:1: ( ':' )
            // InternalElkGraphJson.g:6252:2: ':'
            {
             before(grammarAccess.getJsonMemberAccess().getColonKeyword_1()); 
            match(input,61,FOLLOW_2); 
             after(grammarAccess.getJsonMemberAccess().getColonKeyword_1()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonMember__Group__1__Impl"


    // $ANTLR start "rule__JsonMember__Group__2"
    // InternalElkGraphJson.g:6261:1: rule__JsonMember__Group__2 : rule__JsonMember__Group__2__Impl ;
    public final void rule__JsonMember__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6265:1: ( rule__JsonMember__Group__2__Impl )
            // InternalElkGraphJson.g:6266:2: rule__JsonMember__Group__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__JsonMember__Group__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonMember__Group__2"


    // $ANTLR start "rule__JsonMember__Group__2__Impl"
    // InternalElkGraphJson.g:6272:1: rule__JsonMember__Group__2__Impl : ( ruleJsonValue ) ;
    public final void rule__JsonMember__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6276:1: ( ( ruleJsonValue ) )
            // InternalElkGraphJson.g:6277:1: ( ruleJsonValue )
            {
            // InternalElkGraphJson.g:6277:1: ( ruleJsonValue )
            // InternalElkGraphJson.g:6278:2: ruleJsonValue
            {
             before(grammarAccess.getJsonMemberAccess().getJsonValueParserRuleCall_2()); 
            pushFollow(FOLLOW_2);
            ruleJsonValue();

            state._fsp--;

             after(grammarAccess.getJsonMemberAccess().getJsonValueParserRuleCall_2()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__JsonMember__Group__2__Impl"


    // $ANTLR start "rule__ListValue__Group__0"
    // InternalElkGraphJson.g:6288:1: rule__ListValue__Group__0 : rule__ListValue__Group__0__Impl rule__ListValue__Group__1 ;
    public final void rule__ListValue__Group__0() throws RecognitionException {

        		int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6292:1: ( rule__ListValue__Group__0__Impl rule__ListValue__Group__1 )
            // InternalElkGraphJson.g:6293:2: rule__ListValue__Group__0__Impl rule__ListValue__Group__1
            {
            pushFollow(FOLLOW_22);
            rule__ListValue__Group__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ListValue__Group__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group__0"


    // $ANTLR start "rule__ListValue__Group__0__Impl"
    // InternalElkGraphJson.g:6300:1: rule__ListValue__Group__0__Impl : ( '[' ) ;
    public final void rule__ListValue__Group__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6304:1: ( ( '[' ) )
            // InternalElkGraphJson.g:6305:1: ( '[' )
            {
            // InternalElkGraphJson.g:6305:1: ( '[' )
            // InternalElkGraphJson.g:6306:2: '['
            {
             before(grammarAccess.getListValueAccess().getLeftSquareBracketKeyword_0());
            match(input,62,FOLLOW_2);
             after(grammarAccess.getListValueAccess().getLeftSquareBracketKeyword_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group__0__Impl"


    // $ANTLR start "rule__ListValue__Group__1"
    // InternalElkGraphJson.g:6315:1: rule__ListValue__Group__1 : rule__ListValue__Group__1__Impl rule__ListValue__Group__2 ;
    public final void rule__ListValue__Group__1() throws RecognitionException {

        		int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6319:1: ( rule__ListValue__Group__1__Impl rule__ListValue__Group__2 )
            // InternalElkGraphJson.g:6320:2: rule__ListValue__Group__1__Impl rule__ListValue__Group__2
            {
            pushFollow(FOLLOW_22);
            rule__ListValue__Group__1__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ListValue__Group__2();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group__1"


    // $ANTLR start "rule__ListValue__Group__1__Impl"
    // InternalElkGraphJson.g:6327:1: rule__ListValue__Group__1__Impl : ( ( rule__ListValue__Group_1__0 )? ) ;
    public final void rule__ListValue__Group__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6331:1: ( ( ( rule__ListValue__Group_1__0 )? ) )
            // InternalElkGraphJson.g:6332:1: ( ( rule__ListValue__Group_1__0 )? )
            {
            // InternalElkGraphJson.g:6332:1: ( ( rule__ListValue__Group_1__0 )? )
            // InternalElkGraphJson.g:6333:2: ( rule__ListValue__Group_1__0 )?
            {
             before(grammarAccess.getListValueAccess().getGroup_1());
            // InternalElkGraphJson.g:6334:2: ( rule__ListValue__Group_1__0 )?
            int alt63=2;
            int LA63_0 = input.LA(1);

            if ( (LA63_0==RULE_STRING||(LA63_0>=RULE_SIGNED_INT && LA63_0<=RULE_FLOAT)||(LA63_0>=13 && LA63_0<=15)) ) {
                alt63=1;
            }
            switch (alt63) {
                case 1 :
                    // InternalElkGraphJson.g:6334:3: rule__ListValue__Group_1__0
                    {
                    pushFollow(FOLLOW_2);
                    rule__ListValue__Group_1__0();

                    state._fsp--;


                    }
                    break;

            }

             after(grammarAccess.getListValueAccess().getGroup_1());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group__1__Impl"


    // $ANTLR start "rule__ListValue__Group__2"
    // InternalElkGraphJson.g:6342:1: rule__ListValue__Group__2 : rule__ListValue__Group__2__Impl ;
    public final void rule__ListValue__Group__2() throws RecognitionException {

        		int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6346:1: ( rule__ListValue__Group__2__Impl )
            // InternalElkGraphJson.g:6347:2: rule__ListValue__Group__2__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ListValue__Group__2__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group__2"


    // $ANTLR start "rule__ListValue__Group__2__Impl"
    // InternalElkGraphJson.g:6353:1: rule__ListValue__Group__2__Impl : ( ']' ) ;
    public final void rule__ListValue__Group__2__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6357:1: ( ( ']' ) )
            // InternalElkGraphJson.g:6358:1: ( ']' )
            {
            // InternalElkGraphJson.g:6358:1: ( ']' )
            // InternalElkGraphJson.g:6359:2: ']'
            {
             before(grammarAccess.getListValueAccess().getRightSquareBracketKeyword_2());
            match(input,63,FOLLOW_2);
             after(grammarAccess.getListValueAccess().getRightSquareBracketKeyword_2());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group__2__Impl"


    // $ANTLR start "rule__ListValue__Group_1__0"
    // InternalElkGraphJson.g:6369:1: rule__ListValue__Group_1__0 : rule__ListValue__Group_1__0__Impl rule__ListValue__Group_1__1 ;
    public final void rule__ListValue__Group_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6373:1: ( rule__ListValue__Group_1__0__Impl rule__ListValue__Group_1__1 )
            // InternalElkGraphJson.g:6374:2: rule__ListValue__Group_1__0__Impl rule__ListValue__Group_1__1
            {
            pushFollow(FOLLOW_5);
            rule__ListValue__Group_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ListValue__Group_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group_1__0"


    // $ANTLR start "rule__ListValue__Group_1__0__Impl"
    // InternalElkGraphJson.g:6381:1: rule__ListValue__Group_1__0__Impl : ( ruleListElement ) ;
    public final void rule__ListValue__Group_1__0__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6385:1: ( ( ruleListElement ) )
            // InternalElkGraphJson.g:6386:1: ( ruleListElement )
            {
            // InternalElkGraphJson.g:6386:1: ( ruleListElement )
            // InternalElkGraphJson.g:6387:2: ruleListElement
            {
             before(grammarAccess.getListValueAccess().getListElementParserRuleCall_1_0());
            pushFollow(FOLLOW_2);
            ruleListElement();

            state._fsp--;

             after(grammarAccess.getListValueAccess().getListElementParserRuleCall_1_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group_1__0__Impl"


    // $ANTLR start "rule__ListValue__Group_1__1"
    // InternalElkGraphJson.g:6396:1: rule__ListValue__Group_1__1 : rule__ListValue__Group_1__1__Impl ;
    public final void rule__ListValue__Group_1__1() throws RecognitionException {

        		int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6400:1: ( rule__ListValue__Group_1__1__Impl )
            // InternalElkGraphJson.g:6401:2: rule__ListValue__Group_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ListValue__Group_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group_1__1"


    // $ANTLR start "rule__ListValue__Group_1__1__Impl"
    // InternalElkGraphJson.g:6407:1: rule__ListValue__Group_1__1__Impl : ( ( rule__ListValue__Group_1_1__0 )* ) ;
    public final void rule__ListValue__Group_1__1__Impl() throws RecognitionException {

        		int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6411:1: ( ( ( rule__ListValue__Group_1_1__0 )* ) )
            // InternalElkGraphJson.g:6412:1: ( ( rule__ListValue__Group_1_1__0 )* )
            {
            // InternalElkGraphJson.g:6412:1: ( ( rule__ListValue__Group_1_1__0 )* )
            // InternalElkGraphJson.g:6413:2: ( rule__ListValue__Group_1_1__0 )*
            {
             before(grammarAccess.getListValueAccess().getGroup_1_1());
            // InternalElkGraphJson.g:6414:2: ( rule__ListValue__Group_1_1__0 )*
            loop64:
            do {
                int alt64=2;
                int LA64_0 = input.LA(1);

                if ( (LA64_0==59) ) {
                    alt64=1;
                }


                switch (alt64) {
                case 1 :
                    // InternalElkGraphJson.g:6414:3: rule__ListValue__Group_1_1__0
                    {
                    pushFollow(FOLLOW_6);
                    rule__ListValue__Group_1_1__0();

                    state._fsp--;


                    }
                    break;

                default :
                    break loop64;
                }
            } while (true);

             after(grammarAccess.getListValueAccess().getGroup_1_1());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group_1__1__Impl"


    // $ANTLR start "rule__ListValue__Group_1_1__0"
    // InternalElkGraphJson.g:6423:1: rule__ListValue__Group_1_1__0 : rule__ListValue__Group_1_1__0__Impl rule__ListValue__Group_1_1__1 ;
    public final void rule__ListValue__Group_1_1__0() throws RecognitionException {

        		int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6427:1: ( rule__ListValue__Group_1_1__0__Impl rule__ListValue__Group_1_1__1 )
            // InternalElkGraphJson.g:6428:2: rule__ListValue__Group_1_1__0__Impl rule__ListValue__Group_1_1__1
            {
            pushFollow(FOLLOW_23);
            rule__ListValue__Group_1_1__0__Impl();

            state._fsp--;

            pushFollow(FOLLOW_2);
            rule__ListValue__Group_1_1__1();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group_1_1__0"


    // $ANTLR start "rule__ListValue__Group_1_1__0__Impl"
    // InternalElkGraphJson.g:6435:1: rule__ListValue__Group_1_1__0__Impl : ( ',' ) ;
    public final void rule__ListValue__Group_1_1__0__Impl() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6439:1: ( ( ',' ) )
            // InternalElkGraphJson.g:6440:1: ( ',' )
            {
            // InternalElkGraphJson.g:6440:1: ( ',' )
            // InternalElkGraphJson.g:6441:2: ','
            {
             before(grammarAccess.getListValueAccess().getCommaKeyword_1_1_0());
            match(input,59,FOLLOW_2);
             after(grammarAccess.getListValueAccess().getCommaKeyword_1_1_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group_1_1__0__Impl"


    // $ANTLR start "rule__ListValue__Group_1_1__1"
    // InternalElkGraphJson.g:6450:1: rule__ListValue__Group_1_1__1 : rule__ListValue__Group_1_1__1__Impl ;
    public final void rule__ListValue__Group_1_1__1() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6454:1: ( rule__ListValue__Group_1_1__1__Impl )
            // InternalElkGraphJson.g:6455:2: rule__ListValue__Group_1_1__1__Impl
            {
            pushFollow(FOLLOW_2);
            rule__ListValue__Group_1_1__1__Impl();

            state._fsp--;


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group_1_1__1"


    // $ANTLR start "rule__ListValue__Group_1_1__1__Impl"
    // InternalElkGraphJson.g:6461:1: rule__ListValue__Group_1_1__1__Impl : ( ruleListElement ) ;
    public final void rule__ListValue__Group_1_1__1__Impl() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6465:1: ( ( ruleListElement ) )
            // InternalElkGraphJson.g:6466:1: ( ruleListElement )
            {
            // InternalElkGraphJson.g:6466:1: ( ruleListElement )
            // InternalElkGraphJson.g:6467:2: ruleListElement
            {
             before(grammarAccess.getListValueAccess().getListElementParserRuleCall_1_1_1());
            pushFollow(FOLLOW_2);
            ruleListElement();

            state._fsp--;

             after(grammarAccess.getListValueAccess().getListElementParserRuleCall_1_1_1());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ListValue__Group_1_1__1__Impl"


    // $ANTLR start "rule__LabelElement__TextAssignment_2_2"
    // InternalElkGraphJson.g:6477:1: rule__LabelElement__TextAssignment_2_2 : ( RULE_STRING ) ;
    public final void rule__LabelElement__TextAssignment_2_2() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6481:1: ( ( RULE_STRING ) )
            // InternalElkGraphJson.g:6482:2: ( RULE_STRING )
            {
            // InternalElkGraphJson.g:6482:2: ( RULE_STRING )
            // InternalElkGraphJson.g:6483:3: RULE_STRING
            {
             before(grammarAccess.getLabelElementAccess().getTextSTRINGTerminalRuleCall_2_2_0());
            match(input,RULE_STRING,FOLLOW_2);
             after(grammarAccess.getLabelElementAccess().getTextSTRINGTerminalRuleCall_2_2_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__LabelElement__TextAssignment_2_2"


    // $ANTLR start "rule__ElkEdgeSources__SourcesAssignment_1_0"
    // InternalElkGraphJson.g:6492:1: rule__ElkEdgeSources__SourcesAssignment_1_0 : ( ( RULE_STRING ) ) ;
    public final void rule__ElkEdgeSources__SourcesAssignment_1_0() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6496:1: ( ( ( RULE_STRING ) ) )
            // InternalElkGraphJson.g:6497:2: ( ( RULE_STRING ) )
            {
            // InternalElkGraphJson.g:6497:2: ( ( RULE_STRING ) )
            // InternalElkGraphJson.g:6498:3: ( RULE_STRING )
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getSourcesElkConnectableShapeCrossReference_1_0_0());
            // InternalElkGraphJson.g:6499:3: ( RULE_STRING )
            // InternalElkGraphJson.g:6500:4: RULE_STRING
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getSourcesElkConnectableShapeSTRINGTerminalRuleCall_1_0_0_1());
            match(input,RULE_STRING,FOLLOW_2);
             after(grammarAccess.getElkEdgeSourcesAccess().getSourcesElkConnectableShapeSTRINGTerminalRuleCall_1_0_0_1());

            }

             after(grammarAccess.getElkEdgeSourcesAccess().getSourcesElkConnectableShapeCrossReference_1_0_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__SourcesAssignment_1_0"


    // $ANTLR start "rule__ElkEdgeSources__SourcesAssignment_1_1_1"
    // InternalElkGraphJson.g:6511:1: rule__ElkEdgeSources__SourcesAssignment_1_1_1 : ( ( RULE_STRING ) ) ;
    public final void rule__ElkEdgeSources__SourcesAssignment_1_1_1() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6515:1: ( ( ( RULE_STRING ) ) )
            // InternalElkGraphJson.g:6516:2: ( ( RULE_STRING ) )
            {
            // InternalElkGraphJson.g:6516:2: ( ( RULE_STRING ) )
            // InternalElkGraphJson.g:6517:3: ( RULE_STRING )
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getSourcesElkConnectableShapeCrossReference_1_1_1_0());
            // InternalElkGraphJson.g:6518:3: ( RULE_STRING )
            // InternalElkGraphJson.g:6519:4: RULE_STRING
            {
             before(grammarAccess.getElkEdgeSourcesAccess().getSourcesElkConnectableShapeSTRINGTerminalRuleCall_1_1_1_0_1());
            match(input,RULE_STRING,FOLLOW_2);
             after(grammarAccess.getElkEdgeSourcesAccess().getSourcesElkConnectableShapeSTRINGTerminalRuleCall_1_1_1_0_1());

            }

             after(grammarAccess.getElkEdgeSourcesAccess().getSourcesElkConnectableShapeCrossReference_1_1_1_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeSources__SourcesAssignment_1_1_1"


    // $ANTLR start "rule__ElkEdgeTargets__TargetsAssignment_1_0"
    // InternalElkGraphJson.g:6530:1: rule__ElkEdgeTargets__TargetsAssignment_1_0 : ( ( RULE_STRING ) ) ;
    public final void rule__ElkEdgeTargets__TargetsAssignment_1_0() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6534:1: ( ( ( RULE_STRING ) ) )
            // InternalElkGraphJson.g:6535:2: ( ( RULE_STRING ) )
            {
            // InternalElkGraphJson.g:6535:2: ( ( RULE_STRING ) )
            // InternalElkGraphJson.g:6536:3: ( RULE_STRING )
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getTargetsElkConnectableShapeCrossReference_1_0_0());
            // InternalElkGraphJson.g:6537:3: ( RULE_STRING )
            // InternalElkGraphJson.g:6538:4: RULE_STRING
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getTargetsElkConnectableShapeSTRINGTerminalRuleCall_1_0_0_1());
            match(input,RULE_STRING,FOLLOW_2);
             after(grammarAccess.getElkEdgeTargetsAccess().getTargetsElkConnectableShapeSTRINGTerminalRuleCall_1_0_0_1());

            }

             after(grammarAccess.getElkEdgeTargetsAccess().getTargetsElkConnectableShapeCrossReference_1_0_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__TargetsAssignment_1_0"


    // $ANTLR start "rule__ElkEdgeTargets__TargetsAssignment_1_1_1"
    // InternalElkGraphJson.g:6549:1: rule__ElkEdgeTargets__TargetsAssignment_1_1_1 : ( ( RULE_STRING ) ) ;
    public final void rule__ElkEdgeTargets__TargetsAssignment_1_1_1() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6553:1: ( ( ( RULE_STRING ) ) )
            // InternalElkGraphJson.g:6554:2: ( ( RULE_STRING ) )
            {
            // InternalElkGraphJson.g:6554:2: ( ( RULE_STRING ) )
            // InternalElkGraphJson.g:6555:3: ( RULE_STRING )
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getTargetsElkConnectableShapeCrossReference_1_1_1_0());
            // InternalElkGraphJson.g:6556:3: ( RULE_STRING )
            // InternalElkGraphJson.g:6557:4: RULE_STRING
            {
             before(grammarAccess.getElkEdgeTargetsAccess().getTargetsElkConnectableShapeSTRINGTerminalRuleCall_1_1_1_0_1());
            match(input,RULE_STRING,FOLLOW_2);
             after(grammarAccess.getElkEdgeTargetsAccess().getTargetsElkConnectableShapeSTRINGTerminalRuleCall_1_1_1_0_1());

            }

             after(grammarAccess.getElkEdgeTargetsAccess().getTargetsElkConnectableShapeCrossReference_1_1_1_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkEdgeTargets__TargetsAssignment_1_1_1"


    // $ANTLR start "rule__ElkId__IdentifierAssignment_2"
    // InternalElkGraphJson.g:6568:1: rule__ElkId__IdentifierAssignment_2 : ( RULE_STRING ) ;
    public final void rule__ElkId__IdentifierAssignment_2() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6572:1: ( ( RULE_STRING ) )
            // InternalElkGraphJson.g:6573:2: ( RULE_STRING )
            {
            // InternalElkGraphJson.g:6573:2: ( RULE_STRING )
            // InternalElkGraphJson.g:6574:3: RULE_STRING
            {
             before(grammarAccess.getElkIdAccess().getIdentifierSTRINGTerminalRuleCall_2_0());
            match(input,RULE_STRING,FOLLOW_2);
             after(grammarAccess.getElkIdAccess().getIdentifierSTRINGTerminalRuleCall_2_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkId__IdentifierAssignment_2"


    // $ANTLR start "rule__ElkNodeChildren__ChildrenAssignment_1_0"
    // InternalElkGraphJson.g:6583:1: rule__ElkNodeChildren__ChildrenAssignment_1_0 : ( ruleElkNode ) ;
    public final void rule__ElkNodeChildren__ChildrenAssignment_1_0() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6587:1: ( ( ruleElkNode ) )
            // InternalElkGraphJson.g:6588:2: ( ruleElkNode )
            {
            // InternalElkGraphJson.g:6588:2: ( ruleElkNode )
            // InternalElkGraphJson.g:6589:3: ruleElkNode
            {
             before(grammarAccess.getElkNodeChildrenAccess().getChildrenElkNodeParserRuleCall_1_0_0());
            pushFollow(FOLLOW_2);
            ruleElkNode();

            state._fsp--;

             after(grammarAccess.getElkNodeChildrenAccess().getChildrenElkNodeParserRuleCall_1_0_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__ChildrenAssignment_1_0"


    // $ANTLR start "rule__ElkNodeChildren__ChildrenAssignment_1_1_1"
    // InternalElkGraphJson.g:6598:1: rule__ElkNodeChildren__ChildrenAssignment_1_1_1 : ( ruleElkNode ) ;
    public final void rule__ElkNodeChildren__ChildrenAssignment_1_1_1() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6602:1: ( ( ruleElkNode ) )
            // InternalElkGraphJson.g:6603:2: ( ruleElkNode )
            {
            // InternalElkGraphJson.g:6603:2: ( ruleElkNode )
            // InternalElkGraphJson.g:6604:3: ruleElkNode
            {
             before(grammarAccess.getElkNodeChildrenAccess().getChildrenElkNodeParserRuleCall_1_1_1_0());
            pushFollow(FOLLOW_2);
            ruleElkNode();

            state._fsp--;

             after(grammarAccess.getElkNodeChildrenAccess().getChildrenElkNodeParserRuleCall_1_1_1_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeChildren__ChildrenAssignment_1_1_1"


    // $ANTLR start "rule__ElkNodePorts__PortsAssignment_1_0"
    // InternalElkGraphJson.g:6613:1: rule__ElkNodePorts__PortsAssignment_1_0 : ( ruleElkPort ) ;
    public final void rule__ElkNodePorts__PortsAssignment_1_0() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6617:1: ( ( ruleElkPort ) )
            // InternalElkGraphJson.g:6618:2: ( ruleElkPort )
            {
            // InternalElkGraphJson.g:6618:2: ( ruleElkPort )
            // InternalElkGraphJson.g:6619:3: ruleElkPort
            {
             before(grammarAccess.getElkNodePortsAccess().getPortsElkPortParserRuleCall_1_0_0());
            pushFollow(FOLLOW_2);
            ruleElkPort();

            state._fsp--;

             after(grammarAccess.getElkNodePortsAccess().getPortsElkPortParserRuleCall_1_0_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__PortsAssignment_1_0"


    // $ANTLR start "rule__ElkNodePorts__PortsAssignment_1_1_1"
    // InternalElkGraphJson.g:6628:1: rule__ElkNodePorts__PortsAssignment_1_1_1 : ( ruleElkPort ) ;
    public final void rule__ElkNodePorts__PortsAssignment_1_1_1() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6632:1: ( ( ruleElkPort ) )
            // InternalElkGraphJson.g:6633:2: ( ruleElkPort )
            {
            // InternalElkGraphJson.g:6633:2: ( ruleElkPort )
            // InternalElkGraphJson.g:6634:3: ruleElkPort
            {
             before(grammarAccess.getElkNodePortsAccess().getPortsElkPortParserRuleCall_1_1_1_0());
            pushFollow(FOLLOW_2);
            ruleElkPort();

            state._fsp--;

             after(grammarAccess.getElkNodePortsAccess().getPortsElkPortParserRuleCall_1_1_1_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodePorts__PortsAssignment_1_1_1"


    // $ANTLR start "rule__ElkNodeEdges__ContainedEdgesAssignment_1_0"
    // InternalElkGraphJson.g:6643:1: rule__ElkNodeEdges__ContainedEdgesAssignment_1_0 : ( ruleElkEdge ) ;
    public final void rule__ElkNodeEdges__ContainedEdgesAssignment_1_0() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6647:1: ( ( ruleElkEdge ) )
            // InternalElkGraphJson.g:6648:2: ( ruleElkEdge )
            {
            // InternalElkGraphJson.g:6648:2: ( ruleElkEdge )
            // InternalElkGraphJson.g:6649:3: ruleElkEdge
            {
             before(grammarAccess.getElkNodeEdgesAccess().getContainedEdgesElkEdgeParserRuleCall_1_0_0());
            pushFollow(FOLLOW_2);
            ruleElkEdge();

            state._fsp--;

             after(grammarAccess.getElkNodeEdgesAccess().getContainedEdgesElkEdgeParserRuleCall_1_0_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__ContainedEdgesAssignment_1_0"


    // $ANTLR start "rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1"
    // InternalElkGraphJson.g:6658:1: rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1 : ( ruleElkEdge ) ;
    public final void rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6662:1: ( ( ruleElkEdge ) )
            // InternalElkGraphJson.g:6663:2: ( ruleElkEdge )
            {
            // InternalElkGraphJson.g:6663:2: ( ruleElkEdge )
            // InternalElkGraphJson.g:6664:3: ruleElkEdge
            {
             before(grammarAccess.getElkNodeEdgesAccess().getContainedEdgesElkEdgeParserRuleCall_1_1_1_0()); 
            pushFollow(FOLLOW_2);
            ruleElkEdge();

            state._fsp--;

             after(grammarAccess.getElkNodeEdgesAccess().getContainedEdgesElkEdgeParserRuleCall_1_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkNodeEdges__ContainedEdgesAssignment_1_1_1"


    // $ANTLR start "rule__ElkGraphElementLabels__LabelsAssignment_1_0"
    // InternalElkGraphJson.g:6673:1: rule__ElkGraphElementLabels__LabelsAssignment_1_0 : ( ruleElkLabel ) ;
    public final void rule__ElkGraphElementLabels__LabelsAssignment_1_0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6677:1: ( ( ruleElkLabel ) )
            // InternalElkGraphJson.g:6678:2: ( ruleElkLabel )
            {
            // InternalElkGraphJson.g:6678:2: ( ruleElkLabel )
            // InternalElkGraphJson.g:6679:3: ruleElkLabel
            {
             before(grammarAccess.getElkGraphElementLabelsAccess().getLabelsElkLabelParserRuleCall_1_0_0()); 
            pushFollow(FOLLOW_2);
            ruleElkLabel();

            state._fsp--;

             after(grammarAccess.getElkGraphElementLabelsAccess().getLabelsElkLabelParserRuleCall_1_0_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__LabelsAssignment_1_0"


    // $ANTLR start "rule__ElkGraphElementLabels__LabelsAssignment_1_1_1"
    // InternalElkGraphJson.g:6688:1: rule__ElkGraphElementLabels__LabelsAssignment_1_1_1 : ( ruleElkLabel ) ;
    public final void rule__ElkGraphElementLabels__LabelsAssignment_1_1_1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6692:1: ( ( ruleElkLabel ) )
            // InternalElkGraphJson.g:6693:2: ( ruleElkLabel )
            {
            // InternalElkGraphJson.g:6693:2: ( ruleElkLabel )
            // InternalElkGraphJson.g:6694:3: ruleElkLabel
            {
             before(grammarAccess.getElkGraphElementLabelsAccess().getLabelsElkLabelParserRuleCall_1_1_1_0()); 
            pushFollow(FOLLOW_2);
            ruleElkLabel();

            state._fsp--;

             after(grammarAccess.getElkGraphElementLabelsAccess().getLabelsElkLabelParserRuleCall_1_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementLabels__LabelsAssignment_1_1_1"


    // $ANTLR start "rule__ElkGraphElementProperties__PropertiesAssignment_1_0"
    // InternalElkGraphJson.g:6703:1: rule__ElkGraphElementProperties__PropertiesAssignment_1_0 : ( ruleProperty ) ;
    public final void rule__ElkGraphElementProperties__PropertiesAssignment_1_0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6707:1: ( ( ruleProperty ) )
            // InternalElkGraphJson.g:6708:2: ( ruleProperty )
            {
            // InternalElkGraphJson.g:6708:2: ( ruleProperty )
            // InternalElkGraphJson.g:6709:3: ruleProperty
            {
             before(grammarAccess.getElkGraphElementPropertiesAccess().getPropertiesPropertyParserRuleCall_1_0_0()); 
            pushFollow(FOLLOW_2);
            ruleProperty();

            state._fsp--;

             after(grammarAccess.getElkGraphElementPropertiesAccess().getPropertiesPropertyParserRuleCall_1_0_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__PropertiesAssignment_1_0"


    // $ANTLR start "rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1"
    // InternalElkGraphJson.g:6718:1: rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1 : ( ruleProperty ) ;
    public final void rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6722:1: ( ( ruleProperty ) )
            // InternalElkGraphJson.g:6723:2: ( ruleProperty )
            {
            // InternalElkGraphJson.g:6723:2: ( ruleProperty )
            // InternalElkGraphJson.g:6724:3: ruleProperty
            {
             before(grammarAccess.getElkGraphElementPropertiesAccess().getPropertiesPropertyParserRuleCall_1_1_1_0()); 
            pushFollow(FOLLOW_2);
            ruleProperty();

            state._fsp--;

             after(grammarAccess.getElkGraphElementPropertiesAccess().getPropertiesPropertyParserRuleCall_1_1_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ElkGraphElementProperties__PropertiesAssignment_1_1_1"


    // $ANTLR start "rule__ShapeElement__XAssignment_0_2"
    // InternalElkGraphJson.g:6733:1: rule__ShapeElement__XAssignment_0_2 : ( ruleNumber ) ;
    public final void rule__ShapeElement__XAssignment_0_2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6737:1: ( ( ruleNumber ) )
            // InternalElkGraphJson.g:6738:2: ( ruleNumber )
            {
            // InternalElkGraphJson.g:6738:2: ( ruleNumber )
            // InternalElkGraphJson.g:6739:3: ruleNumber
            {
             before(grammarAccess.getShapeElementAccess().getXNumberParserRuleCall_0_2_0()); 
            pushFollow(FOLLOW_2);
            ruleNumber();

            state._fsp--;

             after(grammarAccess.getShapeElementAccess().getXNumberParserRuleCall_0_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__XAssignment_0_2"


    // $ANTLR start "rule__ShapeElement__YAssignment_1_2"
    // InternalElkGraphJson.g:6748:1: rule__ShapeElement__YAssignment_1_2 : ( ruleNumber ) ;
    public final void rule__ShapeElement__YAssignment_1_2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6752:1: ( ( ruleNumber ) )
            // InternalElkGraphJson.g:6753:2: ( ruleNumber )
            {
            // InternalElkGraphJson.g:6753:2: ( ruleNumber )
            // InternalElkGraphJson.g:6754:3: ruleNumber
            {
             before(grammarAccess.getShapeElementAccess().getYNumberParserRuleCall_1_2_0()); 
            pushFollow(FOLLOW_2);
            ruleNumber();

            state._fsp--;

             after(grammarAccess.getShapeElementAccess().getYNumberParserRuleCall_1_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__YAssignment_1_2"


    // $ANTLR start "rule__ShapeElement__WidthAssignment_2_2"
    // InternalElkGraphJson.g:6763:1: rule__ShapeElement__WidthAssignment_2_2 : ( ruleNumber ) ;
    public final void rule__ShapeElement__WidthAssignment_2_2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6767:1: ( ( ruleNumber ) )
            // InternalElkGraphJson.g:6768:2: ( ruleNumber )
            {
            // InternalElkGraphJson.g:6768:2: ( ruleNumber )
            // InternalElkGraphJson.g:6769:3: ruleNumber
            {
             before(grammarAccess.getShapeElementAccess().getWidthNumberParserRuleCall_2_2_0()); 
            pushFollow(FOLLOW_2);
            ruleNumber();

            state._fsp--;

             after(grammarAccess.getShapeElementAccess().getWidthNumberParserRuleCall_2_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__WidthAssignment_2_2"


    // $ANTLR start "rule__ShapeElement__HeightAssignment_3_2"
    // InternalElkGraphJson.g:6778:1: rule__ShapeElement__HeightAssignment_3_2 : ( ruleNumber ) ;
    public final void rule__ShapeElement__HeightAssignment_3_2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6782:1: ( ( ruleNumber ) )
            // InternalElkGraphJson.g:6783:2: ( ruleNumber )
            {
            // InternalElkGraphJson.g:6783:2: ( ruleNumber )
            // InternalElkGraphJson.g:6784:3: ruleNumber
            {
             before(grammarAccess.getShapeElementAccess().getHeightNumberParserRuleCall_3_2_0()); 
            pushFollow(FOLLOW_2);
            ruleNumber();

            state._fsp--;

             after(grammarAccess.getShapeElementAccess().getHeightNumberParserRuleCall_3_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__ShapeElement__HeightAssignment_3_2"


    // $ANTLR start "rule__Property__KeyAssignment_0"
    // InternalElkGraphJson.g:6793:1: rule__Property__KeyAssignment_0 : ( rulePropertyKey ) ;
    public final void rule__Property__KeyAssignment_0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6797:1: ( ( rulePropertyKey ) )
            // InternalElkGraphJson.g:6798:2: ( rulePropertyKey )
            {
            // InternalElkGraphJson.g:6798:2: ( rulePropertyKey )
            // InternalElkGraphJson.g:6799:3: rulePropertyKey
            {
             before(grammarAccess.getPropertyAccess().getKeyPropertyKeyParserRuleCall_0_0()); 
            pushFollow(FOLLOW_2);
            rulePropertyKey();

            state._fsp--;

             after(grammarAccess.getPropertyAccess().getKeyPropertyKeyParserRuleCall_0_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__KeyAssignment_0"


    // $ANTLR start "rule__Property__ValueAssignment_2_0"
    // InternalElkGraphJson.g:6808:1: rule__Property__ValueAssignment_2_0 : ( ruleStringValue ) ;
    public final void rule__Property__ValueAssignment_2_0() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6812:1: ( ( ruleStringValue ) )
            // InternalElkGraphJson.g:6813:2: ( ruleStringValue )
            {
            // InternalElkGraphJson.g:6813:2: ( ruleStringValue )
            // InternalElkGraphJson.g:6814:3: ruleStringValue
            {
             before(grammarAccess.getPropertyAccess().getValueStringValueParserRuleCall_2_0_0()); 
            pushFollow(FOLLOW_2);
            ruleStringValue();

            state._fsp--;

             after(grammarAccess.getPropertyAccess().getValueStringValueParserRuleCall_2_0_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__ValueAssignment_2_0"


    // $ANTLR start "rule__Property__ValueAssignment_2_1"
    // InternalElkGraphJson.g:6823:1: rule__Property__ValueAssignment_2_1 : ( ruleNumberValue ) ;
    public final void rule__Property__ValueAssignment_2_1() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6827:1: ( ( ruleNumberValue ) )
            // InternalElkGraphJson.g:6828:2: ( ruleNumberValue )
            {
            // InternalElkGraphJson.g:6828:2: ( ruleNumberValue )
            // InternalElkGraphJson.g:6829:3: ruleNumberValue
            {
             before(grammarAccess.getPropertyAccess().getValueNumberValueParserRuleCall_2_1_0()); 
            pushFollow(FOLLOW_2);
            ruleNumberValue();

            state._fsp--;

             after(grammarAccess.getPropertyAccess().getValueNumberValueParserRuleCall_2_1_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__ValueAssignment_2_1"


    // $ANTLR start "rule__Property__ValueAssignment_2_2"
    // InternalElkGraphJson.g:6838:1: rule__Property__ValueAssignment_2_2 : ( ruleBooleanValue ) ;
    public final void rule__Property__ValueAssignment_2_2() throws RecognitionException {

        		int stackSize = keepStackSize();
        	
        try {
            // InternalElkGraphJson.g:6842:1: ( ( ruleBooleanValue ) )
            // InternalElkGraphJson.g:6843:2: ( ruleBooleanValue )
            {
            // InternalElkGraphJson.g:6843:2: ( ruleBooleanValue )
            // InternalElkGraphJson.g:6844:3: ruleBooleanValue
            {
             before(grammarAccess.getPropertyAccess().getValueBooleanValueParserRuleCall_2_2_0()); 
            pushFollow(FOLLOW_2);
            ruleBooleanValue();

            state._fsp--;

             after(grammarAccess.getPropertyAccess().getValueBooleanValueParserRuleCall_2_2_0()); 

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

            	restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__ValueAssignment_2_2"


    // $ANTLR start "rule__Property__ValueAssignment_2_3"
    // InternalElkGraphJson.g:6853:1: rule__Property__ValueAssignment_2_3 : ( ruleListValue ) ;
    public final void rule__Property__ValueAssignment_2_3() throws RecognitionException {

                int stackSize = keepStackSize();

        try {
            // InternalElkGraphJson.g:6857:1: ( ( ruleListValue ) )
            // InternalElkGraphJson.g:6858:2: ( ruleListValue )
            {
            // InternalElkGraphJson.g:6858:2: ( ruleListValue )
            // InternalElkGraphJson.g:6859:3: ruleListValue
            {
             before(grammarAccess.getPropertyAccess().getValueListValueParserRuleCall_2_3_0());
            pushFollow(FOLLOW_2);
            ruleListValue();

            state._fsp--;

             after(grammarAccess.getPropertyAccess().getValueListValueParserRuleCall_2_3_0());

            }


            }

        }
        catch (RecognitionException re) {
            reportError(re);
            recover(input,re);
        }
        finally {

                restoreStackSize(stackSize);

        }
        return ;
    }
    // $ANTLR end "rule__Property__ValueAssignment_2_3"

    // Delegated rules


 

    public static final BitSet FOLLOW_1 = new BitSet(new long[]{0x0000000000000000L});
    public static final BitSet FOLLOW_2 = new BitSet(new long[]{0x0000000000000002L});
    public static final BitSet FOLLOW_3 = new BitSet(new long[]{0x0400000000000000L});
    public static final BitSet FOLLOW_4 = new BitSet(new long[]{0x1801FFFFFFFF0030L});
    public static final BitSet FOLLOW_5 = new BitSet(new long[]{0x0800000000000000L});
    public static final BitSet FOLLOW_6 = new BitSet(new long[]{0x0800000000000002L});
    public static final BitSet FOLLOW_7 = new BitSet(new long[]{0x0001FFFFFFFF0030L});
    public static final BitSet FOLLOW_8 = new BitSet(new long[]{0x2000000000000000L});
    public static final BitSet FOLLOW_9 = new BitSet(new long[]{0x4000000000000000L});
    public static final BitSet FOLLOW_10 = new BitSet(new long[]{0x1800000000000000L});
    public static final BitSet FOLLOW_11 = new BitSet(new long[]{0x0381FFFFFFFF0030L});
    public static final BitSet FOLLOW_12 = new BitSet(new long[]{0x0000000000000010L});
    public static final BitSet FOLLOW_13 = new BitSet(new long[]{0x007FFFFFFFFF0030L});
    public static final BitSet FOLLOW_14 = new BitSet(new long[]{0x8800000000000010L});
    public static final BitSet FOLLOW_15 = new BitSet(new long[]{0x8C00000000000000L});
    public static final BitSet FOLLOW_16 = new BitSet(new long[]{0x1800000000000030L});
    public static final BitSet FOLLOW_17 = new BitSet(new long[]{0x0000000000000030L});
    public static final BitSet FOLLOW_18 = new BitSet(new long[]{0x00000000000000C0L});
    public static final BitSet FOLLOW_19 = new BitSet(new long[]{0x40000000000060D0L});
    public static final BitSet FOLLOW_20 = new BitSet(new long[]{0xCC0000000000E0D0L});
    public static final BitSet FOLLOW_21 = new BitSet(new long[]{0x440000000000E0D0L});
    public static final BitSet FOLLOW_22 = new BitSet(new long[]{0x800000000000E0D0L});
    public static final BitSet FOLLOW_23 = new BitSet(new long[]{0x000000000000E0D0L});

}