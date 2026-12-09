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
package org.eclipse.elk.graph.json.text.validation


import org.eclipse.elk.core.data.LayoutMetaDataService
import org.eclipse.elk.core.data.LayoutOptionData
import org.eclipse.elk.core.util.internal.LayoutOptionProxy
import org.eclipse.elk.graph.impl.ElkPropertyToValueMapEntryImpl
import org.eclipse.xtext.validation.Check

import static org.eclipse.elk.graph.ElkGraphPackage.Literals.*

class ElkGraphJsonValidator extends AbstractElkGraphJsonValidator {

    @Check
    def void checkListPropertyValue(ElkPropertyToValueMapEntryImpl entry) {
        val key = entry.key
        if (key === null)
            return
        val option = if (key instanceof LayoutOptionData) key
                     else LayoutMetaDataService.instance.getOptionData(key.id)
        if (option === null)
            return

        val value = entry.value
        if (value instanceof LayoutOptionProxy) {
            if (value.isList && option.type != LayoutOptionData.Type.LIST) {
                error("The layout option '" + option.id + "' does not accept a list.", ELK_PROPERTY_TO_VALUE_MAP_ENTRY__VALUE)
            } else if (option.type == LayoutOptionData.Type.LIST && value.resolveValue(option) === null) {
                error("Expected a list of " + (option.listElementClass?.simpleName ?: "supported") + " values.",
                    ELK_PROPERTY_TO_VALUE_MAP_ENTRY__VALUE)
            }
        }
    }

}
