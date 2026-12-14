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
package org.eclipse.elk.alg.layered.issues;

import static org.junit.Assert.assertTrue;

import java.util.EnumSet;

import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.PortConstraints;
import org.eclipse.elk.core.options.PortLabelPlacement;
import org.eclipse.elk.core.options.PortSide;
import org.eclipse.elk.core.util.NullElkProgressMonitor;
import org.eclipse.elk.graph.ElkLabel;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.ElkPort;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

/**
 * Checks outside labels with the same right border on fixed-position ports.
 *
 * <pre>
 * Horizontal label spans relative to the first label's left edge:
 *
 * offset:      0       20      40      60
 * P1 label:    [-----------------------]
 * P2 label:            [---------------]
 * P3 label:                    [-------]
 * </pre>
 *
 * The ports are placed on either the north or the south side. All three labels overlap along the horizontal axis,
 * so the layout must separate them vertically.
 */
public class Issue1250Test {

    @BeforeClass
    public static void initializeLayout() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    @Test
    public void testNorthPortLabels() {
        assertPortLabelsAreSeparated(PortSide.NORTH, -10);
    }

    @Test
    public void testSouthPortLabels() {
        assertPortLabelsAreSeparated(PortSide.SOUTH, 100);
    }

    private void assertPortLabelsAreSeparated(final PortSide side, final double portY) {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);

        ElkNode node = ElkGraphUtil.createNode(graph);
        node.setDimensions(100, 100);
        node.setProperty(CoreOptions.PORT_CONSTRAINTS, PortConstraints.FIXED_POS);
        node.setProperty(CoreOptions.PORT_LABELS_PLACEMENT, EnumSet.of(PortLabelPlacement.OUTSIDE));

        // Each label starts at a different x coordinate but ends at the same right border.
        ElkLabel[] labels = new ElkLabel[3];
        ElkPort[] ports = new ElkPort[labels.length];
        for (int i = 0; i < labels.length; i++) {
            ElkPort port = ElkGraphUtil.createPort(node);
            ports[i] = port;
            port.setProperty(CoreOptions.PORT_SIDE, side);
            port.setLocation(10 + 20 * i, portY);
            port.setDimensions(10, 10);
            labels[i] = ElkGraphUtil.createLabel("Label " + (i + 1), port);
            labels[i].setDimensions(60 - 20 * i, 10);
        }

        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

        for (int i = 0; i < labels.length; i++) {
            for (int j = i + 1; j < labels.length; j++) {
                ElkLabel first = labels[i];
                ElkLabel second = labels[j];
                double firstY = ports[i].getY() + first.getY();
                double secondY = ports[j].getY() + second.getY();
                assertTrue(side + " port labels overlap: " + first.getText() + " and " + second.getText(),
                        firstY + first.getHeight() <= secondY || secondY + second.getHeight() <= firstY);
            }
        }
    }

}
