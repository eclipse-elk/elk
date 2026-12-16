/*******************************************************************************
 * Copyright (c) 2026 Kiel University and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.

 * This Source Code may also be made available under the following Secondary
 * Licenses when the conditions for such availability set forth in the Eclipse
 * Public License v. 2.0 are satisfied: GPL-3.0 which is available at
 * https://www.gnu.org/licenses/gpl-3.0-standalone.html.
 *
 * SPDX-License-Identifier: EPL-2.0 OR GPL-3.0-or-later
 *******************************************************************************/
package org.eclipse.elk.core.data;

import static org.junit.Assert.assertEquals;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.util.List;
import java.util.Map;

import org.eclipse.elk.core.data.LayoutOptionData.Type;
import org.eclipse.elk.core.math.ElkPadding;
import org.eclipse.elk.core.util.persistence.ElkGraphResourceFactory;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.eclipse.emf.common.util.URI;
import org.eclipse.emf.ecore.resource.Resource;
import org.junit.Test;

/** Checks that XMI preserves list elements with embedded notation and escaped characters. */
public class LayoutOptionListPersistenceTest {

    @Test
    public void testListRoundTrip() throws Exception {
        LayoutOptionData strings = option("strings", Type.STRING, String.class);
        LayoutOptionData padding = option("padding", Type.OBJECT, ElkPadding.class);
        LayoutMetaDataService.getInstance().registerLayoutMetaDataProviders(registry -> {
            registry.register(strings);
            registry.register(padding);
        });

        List<String> stringValues = List.of("", "null", "comma, brackets [] and \"quotes\"", "line one\nline two");
        List<ElkPadding> paddingValues = List.of(new ElkPadding(1, 2, 3, 4), new ElkPadding(5));
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(strings, stringValues);
        graph.setProperty(padding, paddingValues);

        ElkGraphResourceFactory factory = new ElkGraphResourceFactory();
        Resource resource = factory.createResource(URI.createURI("list-options.elkg"));
        resource.getContents().add(graph);
        ByteArrayOutputStream xml = new ByteArrayOutputStream();
        resource.save(xml, Map.of());

        Resource loaded = factory.createResource(URI.createURI("list-options.elkg"));
        loaded.load(new ByteArrayInputStream(xml.toByteArray()), Map.of());
        ElkNode copy = (ElkNode) loaded.getContents().get(0);
        assertEquals(stringValues, copy.getProperty(strings));
        assertEquals(paddingValues, copy.getProperty(padding));
    }

    private static LayoutOptionData option(final String id, final Type type, final Class<?> elementClass) {
        return new LayoutOptionData.Builder().id("org.eclipse.elk.core.test.persistence." + id)
                .name(id).group("persistence").description("")
                .type(Type.LIST).optionClass(List.class).listElementType(type).listElementClass(elementClass).create();
    }
}
