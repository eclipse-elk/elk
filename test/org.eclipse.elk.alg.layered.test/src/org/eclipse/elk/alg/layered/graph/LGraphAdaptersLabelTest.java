/*******************************************************************************
 * Copyright (c) 2026 Obeo and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.
 *
 * SPDX-License-Identifier: EPL-2.0
 *******************************************************************************/
package org.eclipse.elk.alg.layered.graph;

import static org.junit.Assert.assertEquals;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.eclipse.elk.core.util.adapters.GraphAdapters.NodeAdapter;
import org.junit.Test;

/** Adapting labels does not require the node to be attached to a graph. */
public class LGraphAdaptersLabelTest {

    @Test
    public void detachedNodeKeepsItsLabelOrder() {
        LNode node = new LNode(null);
        node.getLabels().add(new LLabel("first"));
        node.getLabels().add(new LLabel("second"));
        NodeAdapter<?> adapter = LGraphAdapters.adapt(node, false);
        List<String> texts = new ArrayList<>();
        adapter.getLabels().forEach(label -> texts.add(label.getText()));
        assertEquals(Arrays.asList("first", "second"), texts);
    }
}
