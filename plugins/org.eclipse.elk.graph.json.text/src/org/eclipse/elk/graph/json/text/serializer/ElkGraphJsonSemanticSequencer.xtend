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
package org.eclipse.elk.graph.json.text.serializer

import com.google.inject.Inject
import java.util.List
import java.util.Map
import org.eclipse.elk.core.util.internal.LayoutOptionProxy
import org.eclipse.elk.graph.impl.ElkPropertyToValueMapEntryImpl
import org.eclipse.elk.graph.json.text.services.ElkGraphJsonGrammarAccess
import org.eclipse.xtext.serializer.ISerializationContext

class ElkGraphJsonSemanticSequencer extends AbstractElkGraphJsonSemanticSequencer {

    @Inject ElkGraphJsonGrammarAccess grammarAccess

    override protected sequence_Property(ISerializationContext context, Map.Entry semanticObject) {
        if (semanticObject instanceof ElkPropertyToValueMapEntryImpl) {
            val value = semanticObject.value
            if (value instanceof List<?> || (value instanceof LayoutOptionProxy && (value as LayoutOptionProxy).isList)) {
                val feeder = createSequencerFeeder(context, semanticObject)
                feeder.accept(grammarAccess.propertyAccess.keyPropertyKeyParserRuleCall_0_0, semanticObject.key)
                feeder.accept(grammarAccess.propertyAccess.valueListValueParserRuleCall_2_3_0, value)
                feeder.finish()
                return
            }
        }
        super.sequence_Property(context, semanticObject)
    }
}
