/*******************************************************************************
 * Copyright (c) 2017, 2020 Kiel University and others.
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
package org.eclipse.elk.graph.json.test

import com.google.common.base.CharMatcher
import com.google.gson.JsonParser
import java.util.List
import org.eclipse.elk.alg.test.PlainJavaInitialization
import org.eclipse.elk.core.data.LayoutMetaDataService
import org.eclipse.elk.core.data.LayoutOptionData
import org.eclipse.elk.core.options.CoreOptions
import org.eclipse.elk.core.options.Direction
import org.eclipse.elk.graph.json.ElkGraphJson
import org.eclipse.elk.graph.util.ElkGraphUtil
import org.junit.BeforeClass
import org.junit.Test

import static org.junit.Assert.*

/**
 */
class LayoutOptionsTest {
    
    static val INTEGER_LIST = new LayoutOptionData.Builder()
        .id("org.eclipse.elk.graph.json.test.integerList")
        .group("test")
        .type(LayoutOptionData.Type.LIST)
        .optionClass(List)
        .listElementClass(Integer)
        .create

    @BeforeClass
    static def void init() {
        PlainJavaInitialization.initializePlainJavaLayout
        LayoutMetaDataService.instance.registerLayoutMetaDataProviders([ registry | registry.register(INTEGER_LIST) ])
    }
    
    @Test
    def void testImportLayoutOptions() {
        val graph = '''
        {
          "id": "root",
          "layoutOptions": {
            "elk.direction": "DOWN"
          }
        }
        '''
        val root = ElkGraphJson.forGraph(graph).toElk
        assertTrue(root.hasProperty(CoreOptions.DIRECTION))
        assertEquals(Direction.DOWN, root.getProperty(CoreOptions.DIRECTION))        
    }

    @Test
    def void testImportPropertiesLegacy() {
        val graph = '''
        {
          "id": "root",
          "properties": {
            "elk.direction": "DOWN"
          }
        }
        '''
        val root = ElkGraphJson.forGraph(graph).toElk
        assertTrue(root.hasProperty(CoreOptions.DIRECTION))
        assertEquals(Direction.DOWN, root.getProperty(CoreOptions.DIRECTION))        
    }    

    @Test
    def void testImportLayoutOptionsHavePriority() {
        val graph = '''
        {
          "id": "root",
          "layoutOptions": {
            "elk.direction": "UP"
          },
          "properties": {
            "elk.direction": "DOWN"
          }
        }
        '''
        val root = ElkGraphJson.forGraph(graph).toElk
        assertTrue(root.hasProperty(CoreOptions.DIRECTION))
        assertEquals(Direction.UP, root.getProperty(CoreOptions.DIRECTION))        
    } 
 
    @Test
    def void exportLayoutOptions() {
        val root = ElkGraphUtil.createGraph
        root.setProperty(CoreOptions.DIRECTION, Direction.UP)
        
        val json = ElkGraphJson.forGraph(root).toJson
        
        val expected = '''{"id":"n0","layoutOptions":{"elk.direction":"UP"}}'''
        val cleanJson = CharMatcher.whitespace.removeFrom(json)
        
        assertEquals(expected, cleanJson)
    }
    

    @Test
    def void testIntegerListRoundTrip() {
        val root = importIntegerList("[7, -2147483648, 7, 2147483647]")
        assertEquals(#[7, Integer.MIN_VALUE, 7, Integer.MAX_VALUE], root.getProperty(INTEGER_LIST))

        val json = ElkGraphJson.forGraph(root).shortLayoutOptionKeys(false).toJson
        val options = JsonParser.parseString(json).asJsonObject.getAsJsonObject("layoutOptions")
        val array = options.getAsJsonArray(INTEGER_LIST.id)
        assertEquals("[7,-2147483648,7,2147483647]", array.toString)
        assertEquals(root.getProperty(INTEGER_LIST), ElkGraphJson.forGraph(json).toElk.getProperty(INTEGER_LIST))
    }

    @Test
    def void testEmptyIntegerList() {
        val root = importIntegerList("[]")
        assertTrue(root.hasProperty(INTEGER_LIST))
        assertEquals(#[], root.getProperty(INTEGER_LIST))
        val roundTrip = ElkGraphJson.forGraph(ElkGraphJson.forGraph(root).toJson).toElk
        assertTrue(roundTrip.hasProperty(INTEGER_LIST))
        assertEquals(#[], roundTrip.getProperty(INTEGER_LIST))
    }

    @Test
    def void testInvalidIntegerListsAreIgnored() {
        for (invalid : #['"[]"', '17', 'null', '{}', '[1, null]', '[true]', '[[]]', '["1"]',
            '[1.5]', '[1.0]', '[1e2]', '[2147483648]', '[-2147483649]']) {
            assertFalse(invalid, importIntegerList(invalid).hasProperty(INTEGER_LIST))
        }
    }

    @Test
    def void testArraysForUnknownAndScalarOptionsAreIgnored() {
        val graph = '''
        {
          "id": "root",
          "layoutOptions": {
            "elk.direction": ["DOWN"],
            "unregistered.option": [1, 2]
          }
        }
        '''
        assertFalse(ElkGraphJson.forGraph(graph).toElk.hasProperty(CoreOptions.DIRECTION))
    }

    private def importIntegerList(String value) {
        ElkGraphJson.forGraph('''
        {
          "id": "root",
          "layoutOptions": {
            "«INTEGER_LIST.id»": «value»
          }
        }
        ''').toElk
    }
}